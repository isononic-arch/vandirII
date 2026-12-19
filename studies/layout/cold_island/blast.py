"""A blast a decade or two ago, drawn by rule on the cold island's 64 m region run (PROPOSAL; Nick's thought, not a ruling).

    python3 -m studies.layout.cold_island.blast RUN.npz OUT.npz

What it carves, from config/cold_island.yaml `blast` (README, "A blast a decade or two ago"):
1. a horseshoe crater open to the north, its back wall just south of the old summit, its floor at floor_m falling toward
   the breach (St Helens 1980; Bezymianny 1956);
2. a breach channel down the north flank, fading out at the coast;
3. the slid mass as hummocky ground in a fan at the north foot and out into the sea, building a new point of land
   (Augustine 1883, Ritter 1888);
4. mudflow fills along the largest valleys from the summit, with fresh fans where they meet the sea (Redoubt).
Fifteen years is too young for any of the map's simulated processes, so the forms are drawn by rule, as the brief's
spits and bars are. Everything else in the file is kept; ground the blast changed is marked (`blast_zone`, `blast_kind`:
1 crater, 2 breach, 3 slide, 4 mudflow).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[3]


def load_cfg():
    return yaml.safe_load((ROOT / "config" / "cold_island.yaml").read_text())["blast"]


def crater_forms(new, h, kind, crater_m, fl, floor, u, v, vc, W, L, dx, f, ocean):
    """What a real blast crater holds twenty years on, drawn on fine cells (St Helens 1980 to 2000, Bezymianny 1956 to 1976):
    a gully down the floor to the breach; a lava dome set back from the breach (bare rock); chutes cut into the walls every
    60 to 120 m with talus cones at their feet; rotated slump blocks stepping down below the rim. kind: 5 dome."""
    rng = np.random.default_rng(f.get("seed", 17))
    km = dx / 1000.0
    # polar coordinates about the crater's middle (u across, along toward the opening), in metres
    a_ = (vc - 0.5) * L * 1000.0
    x_ = u * 1000.0
    phi = np.arctan2(x_, -a_)                                           # 0 toward the back wall, +-pi toward the breach
    rad = np.hypot(x_, a_)
    wall = crater_m & ~fl
    # 1. the breach gully: a V cut down the floor's middle line and on down the breach
    gw, gd = f.get("gully_width_m", 40.0), f.get("gully_depth_m", 18.0)
    on_line = (np.abs(x_) < gw) & (vc > 0.25) & ~ocean
    cut = gd * np.clip(1 - np.abs(x_) / gw, 0, 1) * np.clip((vc - 0.25) / 0.3, 0, 1)
    new = np.where(on_line & (crater_m | (vc > 1)), new - cut, new)
    # 2. the dome: about a quarter of the crater's width across, set back from the breach, blocky
    Rd = W * 1000.0 * f.get("dome_share", 0.25) / 2
    dc_a = (f.get("dome_at", 0.38) - 0.5) * L * 1000.0
    rd0 = np.hypot(x_ - Rd * 0.15, a_ - dc_a)
    pd = np.arctan2(x_ - Rd * 0.15, a_ - dc_a)
    lob = 1 + 0.18 * np.sin(3 * pd + 1.1) + 0.1 * np.sin(5 * pd + 0.3) + 0.06 * np.sin(8 * pd + 2.0)   # a lobed outline
    rd = rd0 / lob
    # a lava dome: steep blocky flanks and a flattish, rubbly, crease-split top (St Helens' 1980-86 dome; Bezymianny's)
    dome = f.get("dome_m", 80.0) * np.clip(1 - (rd / Rd) ** 4, 0, 1) ** 0.5
    blocks = (ndi.gaussian_filter(rng.standard_normal(new.shape), max(1.0, 10 / dx)) * f.get("dome_rough_m", 6.0)
              + ndi.gaussian_filter(rng.standard_normal(new.shape), max(1.0, 30 / dx)) * f.get("dome_rough_m", 6.0) * 1.5)
    crease = 0.25 * f.get("dome_m", 80.0) * np.exp(-((np.abs(np.angle(np.exp(1j * (pd - 0.6)))) * rd0) / 8.0) ** 2) * (rd < 0.85 * Rd)
    dm = rd < Rd
    new = np.where(dm & fl, np.maximum(new, floor + dome + blocks * np.clip(rd / Rd + 0.5, 0, 1) - crease), new)
    kind[dm & fl] = 5
    # 3. chutes in the walls with talus cones at their feet
    perim = np.pi * (W + L) / 2 * 1000.0
    spacing = rng.uniform(*f.get("chute_spacing_m", [60, 120]), size=200)
    angles, s_ = [], 0.0
    for sp in spacing:
        s_ += sp
        if s_ >= perim:
            break
        angles.append(-np.pi + 2 * np.pi * s_ / perim)
    cw, cdep = f.get("chute_width_m", 18.0), f.get("chute_depth_m", 14.0)
    wall_h = np.clip(new - floor, 0, None)
    for ang in angles:
        if abs(abs(ang) - np.pi) < 0.35:                               # none in the breach
            continue
        dphi = np.angle(np.exp(1j * (phi - ang)))
        lat_m = np.abs(dphi) * np.maximum(rad, 1.0)
        chute = wall & (lat_m < cw)
        frac = np.clip(wall_h / np.maximum(wall_h[wall].max() if wall.any() else 1, 1), 0, 1)
        new = np.where(chute, new - cdep * np.clip(1 - lat_m / cw, 0, 1) * (0.3 + 0.7 * frac), new)
        # its cone: on the floor where the chute's line meets it
        foot = fl & (np.abs(dphi) * np.maximum(rad, 1.0) < cw * 2)
        if foot.any():
            fr = rad[foot].max()
            sel = foot & (rad > fr - 3 * dx)
            fy, fx = np.argwhere(sel).mean(0) if sel.any() else np.argwhere(foot).mean(0)
            yy, xx = np.mgrid[:new.shape[0], :new.shape[1]]
            rc = np.hypot(yy - fy, xx - fx) * dx
            R = rng.uniform(*f.get("cone_radius_m", [40, 80]))
            cone = f.get("cone_m", 18.0) * np.clip(1 - rc / R, 0, None)
            new = np.where(fl & ~dm, new + cone, new)
    # 4. rotated slump blocks below the rim: an arc of upper wall dropped and tilted back toward its fresh scarp
    for _ in range(int(f.get("slumps", 4))):
        a0 = rng.uniform(-2.4, 2.4)
        half = rng.uniform(0.15, 0.3)
        arc = wall & (np.abs(np.angle(np.exp(1j * (phi - a0)))) < half)
        if not arc.any():
            continue
        hw = wall_h[arc]
        top = np.percentile(hw, 95)
        band = arc & (wall_h > 0.45 * top) & (wall_h < 0.85 * top)
        t = np.clip((wall_h - 0.45 * top) / (0.4 * top + 1e-9), 0, 1)     # 0 at the block's foot, 1 at its head
        drop = f.get("slump_drop_m", 30.0) * (0.4 + 0.6 * t) - f.get("slump_tilt_m", 12.0) * (1 - t)
        new = np.where(band, new - np.clip(drop, 0, None), new)
    new = np.where(ocean, np.minimum(new, h), new)
    return new, kind


def carve(d: dict, c: dict) -> dict:
    h = d["h"].astype(np.float64).copy()
    dx = float(d["dx"])
    ocean = d["ocean"].copy()
    ny, nx = h.shape
    land_id = d["land_id"]
    names = [str(n) for n in d["lands"]]
    isl = land_id == names.index("cold_isle")
    hs = np.where(isl & ~ocean, h, -1e9)
    rs, cs = np.unravel_index(np.argmax(hs), h.shape)
    summit = float(h[rs, cs])
    yy, xx = np.mgrid[:ny, :nx]
    b = np.radians(c["bearing_deg"])
    ue, un = np.sin(b), np.cos(b)                                     # unit vector toward the opening (east, north)
    # local coordinates in km: v along the opening (north positive), u across it
    ex, ny_ = (xx - cs) * dx / 1000.0, -(yy - rs) * dx / 1000.0        # east and north of the summit
    v = ex * ue + ny_ * un
    u = ex * un - ny_ * ue
    W, L = c["crater_km"]
    back = c["back_km"]
    vc = (v + back) / L                                               # 0 at the back wall, 1 at the opening
    # a horseshoe: an ellipse whose back is round and whose front is open (straight sides toward the breach)
    th = np.arctan2(u, (0.5 - vc) * L / (W / 2) * (W / 2))             # angle about the crater's middle
    lobes = 1 + c.get("lobes", 0.12) * np.sin(3 * th + 0.9) + 0.6 * c.get("lobes", 0.12) * np.sin(5 * th + 2.3)
    ell = (u / (W / 2)) ** 2 + np.clip((0.5 - vc) / 0.5, 0, None) ** 2 <= lobes ** 2      # a ragged outline, not an oval
    crater = ell & (vc >= 0) & (vc <= 1)
    floor = c["floor_m"] - c["floor_fall"] * 1000 * np.clip(vc * L, 0, None)
    new = h.copy()
    kind = np.zeros(h.shape, np.uint8)
    # the floor lies inside the outline; the walls rise from it at the wall angle until they meet the old ground, so the rim
    # stands where the walls run out, as fallen-back crater walls do (St Helens' walls: 35 to 45 degrees above talus)
    inset = max(1, int(round(c.get("wall_inset_km", 0.08) * 1000 / dx)))
    fl = ndi.binary_erosion(crater, iterations=inset) if crater.sum() > 4 * inset * inset else crater
    tw = np.tan(np.radians(c.get("wall_deg", 42)))
    dist, (ir, ic) = ndi.distance_transform_edt(~fl, return_indices=True)
    cap = floor[ir, ic] + tw * dist * dx
    m = (cap < h) & (dist * dx < 1000)
    new[m] = cap[m]
    kind[m] = 1
    rng0 = np.random.default_rng(c.get("seed", 5))
    rough = ndi.gaussian_filter(rng0.standard_normal(h.shape), max(1.0, 60 / dx))
    rough /= rough[m].std() + 1e-9 if m.any() else 1.0
    talus = c.get("talus_m", 18) * np.clip(1 - dist * dx / c.get("talus_km", 0.12) / 1000, 0, 1) * fl   # aprons at the wall feet
    fine = dx < 32 and c.get("crater_forms")                           # the crater's own forms need cells finer than the walls
    if fine:
        talus = talus * c["crater_forms"].get("apron_share", 0.3)      # a thin apron; the talus gathers in cones below the chutes
    new = np.where(m, new + talus + c.get("floor_rough_m", 6) * np.clip(rough, -2, 2) * fl, new)
    if fine:
        new, kind = crater_forms(new, h, kind, m, fl, floor, u, v, vc, W, L, dx, c["crater_forms"], ocean)
    # the breach channel down the north flank, fading to nothing at the coast
    br = (np.abs(u) <= c["breach_km"] / 2) & (vc > 1) & ~ocean
    if br.any():
        hv = h[br]
        top = float(hv.max()) if hv.size else 0.0
        depth = c["breach_depth_m"] * np.clip(h / max(top, 1.0), 0, 1)
        cut = np.where(br, np.minimum(h, np.maximum(h - depth, 0.5)), h)
        sel = br & (cut < new)
        new[sel] = cut[sel]
        kind[sel & (kind == 0)] = 2
    removed = float(np.clip(h - new, 0, None).sum() * dx * dx)
    # the slid mass: a fan of hummocks at the breach foot, out into the sea
    a = c["avalanche"]
    fv0 = float(v[br].max()) if br.any() else float(v[crater].max())
    foot_v = max(fv0 - 0.6, float(v[crater].max()))
    dv = v - foot_v
    ang = np.degrees(np.arctan2(u, np.maximum(dv, 1e-6)))
    fan = (dv > 0) & (dv <= a["fan_km"][1]) & (np.abs(ang) <= a["fan_deg"] / 2)
    rng = np.random.default_rng(a["seed"])
    k = max(2, int(round(a["hummock_km"] * 1000 / dx)))
    bumps = ndi.gaussian_filter(rng.standard_normal(h.shape), k / 2.0)
    bumps = bumps / (bumps[fan].std() + 1e-9)
    shape_r = np.clip(1 - dv / a["fan_km"][1], 0, 1) * np.clip(1 - np.abs(ang) / (a["fan_deg"] / 2), 0, 1)
    base = shape_r ** 0.7
    hmin, hmax = a["hummock_m"]
    lump = np.clip(bumps, -1.5, 2.5) * (hmax - hmin) / 4.0 + (hmin + hmax) / 2.0
    thick = np.where(fan, base * np.maximum(lump, 2.0), 0.0)
    vol_on = a["share_on_land"] * removed
    if thick.sum() > 0:
        thick *= vol_on / (thick.sum() * dx * dx)
    new = new + thick
    kind[(thick > 1.0) & (kind == 0)] = 3
    # mudflows: the largest valleys from near the summit, traced down the run's own flow paths
    lh = c["lahars"]
    recv = d["recv"].ravel()
    q = d["q"].ravel()
    near = (np.hypot(ex, ny_) <= lh["reach_km"]) & isl & ~crater & ~ocean & (h > lh.get("start_share", 0.55) * summit)   # valley heads high on the cone
    starts = np.flatnonzero(near.ravel())
    paths, used = [], set()
    order = starts[np.argsort(-q[starts])]
    for s0 in order:
        path, i = [], int(s0)
        for _ in range(4000):
            if i < 0 or ocean.ravel()[i]:
                break
            path.append(i)
            j = int(recv[i])
            if j == i:
                break
            i = j
        if len(path) < 5:
            continue
        mouth = path[-1]
        if any(np.hypot((mouth % nx) - (m2 % nx), (mouth // nx) - (m2 // nx)) * dx < 800 for m2 in used):
            continue
        used.add(mouth)
        paths.append(path)
        if len(paths) >= lh["count"]:
            break
    flat = new.ravel()                                                # views: changes land in new and kind
    kflat = kind.ravel()
    half = lh.get("fill_width_m", dx) / 2.0                             # the fill's half-width in metres, as on the 64 m design
    for path in paths:
        idx = np.array(path)
        if half > dx:                                                  # finer than the design: a fill that widens downstream and
            pm = np.zeros(h.shape, bool)                               # thins to nothing at its edges, as a valley-floor deposit does
            pm.ravel()[idx] = True
            pos = np.zeros(h.shape)
            pos.ravel()[idx] = np.linspace(0, 1, idx.size)
            dd, (pr, pc) = ndi.distance_transform_edt(~pm, return_indices=True)
            tt = pos[pr, pc]
            hw = half * (0.4 + 0.6 * tt)
            q_ = dd * dx / hw                                          # 0 on the path's line, 1 at the deposit's edge
            lev = lh.get("levee", 0.5) * np.exp(-((q_ - 0.8) / 0.12) ** 2)   # levees: the flow's edges stop first and stand higher
            th = lh["fill_m"] * (0.5 + 0.5 * tt) * np.clip(1 - q_ ** 2 + lev, 0, None) * (q_ < 1) * ~ocean
            new += th
            kind[(th > 0.3) & (kind == 0)] = 4
            # lobes at the mouth: overlapping tongues spreading out from the valley, each with a steep bouldery front
            r_m, c_m = divmod(int(idx[-1]), nx)
            vdir = np.array([r_m - divmod(int(idx[max(0, idx.size - 12)]), nx)[0], c_m - divmod(int(idx[max(0, idx.size - 12)]), nx)[1]], float)
            vdir /= max(np.hypot(*vdir), 1e-9)
            rng_l = np.random.default_rng(int(idx[-1]) % 100000)
            fan_r = lh["fan_km"] * 1000 / dx
            for _ in range(int(rng_l.integers(3, 6))):
                ang = rng_l.normal(0, 0.6)
                ca, sa = np.cos(ang), np.sin(ang)
                d_ = np.array([vdir[0] * ca - vdir[1] * sa, vdir[0] * sa + vdir[1] * ca])
                L_ = fan_r * rng_l.uniform(0.6, 1.1)
                W_ = L_ * rng_l.uniform(0.35, 0.6)
                ry, rx = yy - (r_m + d_[0] * L_ * 0.45), xx - (c_m + d_[1] * L_ * 0.45)
                along = (ry * d_[0] + rx * d_[1]) / (L_ / 2)
                across = (-ry * d_[1] + rx * d_[0]) / (W_ / 2)
                rr_ = np.hypot(along, across)
                body = lh["fan_m"] * np.sqrt(np.clip(1 - rr_ ** 2, 0, 1))
                front = lh.get("front_m", 3.0) * np.exp(-((rr_ - 0.92) / 0.07) ** 2) * (along > 0)
                lobe = (body + front) * (h > -15)
                new += lobe
                kind[(lobe > 0.5) & (kind == 0)] = 4
                for _b in range(int(rng_l.integers(2, 4))):               # braided channels across the lobe
                    bang = ang + rng_l.normal(0, 0.35)
                    cb, sb = np.cos(bang), np.sin(bang)
                    bd = np.array([vdir[0] * cb - vdir[1] * sb, vdir[0] * sb + vdir[1] * cb])
                    ry2, rx2 = yy - r_m, xx - c_m
                    al = ry2 * bd[0] + rx2 * bd[1]
                    ac = -ry2 * bd[1] + rx2 * bd[0] + 3.0 * np.sin(al * dx / 60.0 + rng_l.uniform(0, 6))
                    ch = (np.abs(ac) * dx < lh.get("braid_width_m", 10.0)) & (al > 0) & (al < L_) & (lobe > 0.5)
                    new = np.where(ch, new - lh.get("braid_depth_m", 1.5), new)
            blocks = rng_l.uniform(0, lh.get("blocks_m", 1.5), h.shape)     # boulders on the lobes
            new += np.where((kind == 4) & (new > h + 1), blocks, 0)
            continue
        flat[idx] += lh["fill_m"]
        kflat[idx[kflat[idx] == 0]] = 4
        r, cc = divmod(int(idx[-1]), nx)
        fan2 = np.hypot(xx - cc, yy - r) * dx / 1000.0 <= lh["fan_km"]
        add = np.where(fan2, lh["fan_m"] * (1 - np.hypot(xx - cc, yy - r) * dx / 1000.0 / lh["fan_km"]), 0)
        new += add * (h > -15)
        kind[(add > 0.5) & (h > -15) & (kind == 0)] = 4
    out = dict(d)
    out["h"] = new.astype(np.float32)
    out["surf"] = np.maximum(d["surf"], out["h"])
    out["ocean"] = ocean & (out["h"] < 0)
    out["blast_zone"] = kind > 0
    out["blast_kind"] = kind
    rep = dict(old_summit_m=round(summit), new_summit_m=round(float(out["h"][isl].max())),
               crater_cells=int((kind == 1).sum()), crater_floor_m=[round(float(new[kind == 1].min())), round(float(new[kind == 1].max()))] if (kind == 1).any() else None,
               removed_km3=round(removed / 1e9, 4), slide_on_land_km3=round(vol_on / 1e9, 4),
               new_land_km2=round(float(((~out["ocean"]) & ocean).sum() * dx * dx / 1e6), 3),
               land_km2_before=round(float((~ocean & isl).sum() * dx * dx / 1e6), 2),
               land_km2_after=round(float((~out["ocean"] & (isl | ((~out["ocean"]) & ocean))).sum() * dx * dx / 1e6), 2),
               lahar_valleys=len(paths))
    return out, rep


def main(argv):
    src, dst = Path(argv[0]), Path(argv[1])
    d = dict(np.load(src))
    out, rep = carve(d, load_cfg())
    np.savez_compressed(dst, **out)
    dst.with_suffix(".json").write_text(json.dumps(rep, indent=1))
    print(json.dumps(rep))


if __name__ == "__main__":
    main(sys.argv[1:])
