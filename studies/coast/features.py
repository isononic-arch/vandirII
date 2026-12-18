"""The coast features the tide, wave and coast maps predict, with world-km positions (PROPOSAL).

    python3 -m studies.coast.features        # needs out/coast/tides_64.npz and coast_64.npz -> out/coast/features.json, features.txt

Each finder is a plain rule on the 64 m maps:

- tidal races: local peaks of the spring current above `tides.race_speed_ms`, 4 km apart
- funnel estuaries and the other mouth types: from sim/coast.py mouths()
- spits: a sandy shore whose net drift runs off the end of the coast into shallow water (under 15 m); the spit grows
  along the drift until the water deepens, the far shore is near (an inlet stays open), or the sand runs out
- tombolos and salients: islands whose length is at least the gap to the shore (Ls/X > 1, the rule for detached
  breakwaters, Ming and Chiew 2000), gap under 8 m deep, with waves and sand; tidal islands: the gap dries at low springs
- barriers: stretches of high barrier potential (gentle shelf, sand, moderate waves, small tide)
- flats, marsh, mangrove, dunes, skerries, stacks, surf: the largest patches of each type
Everything here is new land or a new shore type proposed by the maps, small (each new piece under 2 km2).
"""
from __future__ import annotations

import json
import sys

import numpy as np
from scipy import ndimage as ndi

from sim import coast as C
from sim import tides as TD

OUT = C.OUT


def nms_points(xy, score, radius_km):
    order = np.argsort(-score)
    keep = []
    for i in order:
        if all(np.hypot(*(xy[i] - xy[j])) >= radius_km for j in keep):
            keep.append(i)
    return keep


def load():
    d = np.load(C.L0, allow_pickle=True)
    L = dict(h=d["h"], ocean=d["ocean"].astype(bool), dx=float(d["dx"]), x0=float(d["x0"]), z0=float(d["z0"]),
             land_id=d["land_id"], lands=[str(s) for s in d["lands"]], units=d["units"])
    K = dict(np.load(OUT / "coast_64.npz", allow_pickle=True))
    return L, K


def xy_of(L, r, c):
    return (L["x0"] + (np.asarray(c) + 0.5) * L["dx"]) / 1000.0, (L["z0"] + (np.asarray(r) + 0.5) * L["dx"]) / 1000.0


def land_name(L, r, c):
    lid = L["land_id"]
    r0, r1, c0, c1 = max(0, r - 30), r + 31, max(0, c - 30), c + 31
    w = lid[r0:r1, c0:c1]
    w = w[w < len(L["lands"])]
    if not len(w):
        return "open sea"
    return L["lands"][int(np.bincount(w).argmax())]


def races(L, K, cfg, top=12):
    cur = K["tide_current_spring"]
    mx = ndi.maximum_filter(cur, size=int(4000 / L["dx"]))
    r, c = np.nonzero((cur >= mx) & (cur >= cfg["tides"]["race_speed_ms"] * 0.8) & L["ocean"])
    x, y = xy_of(L, r, c)
    keep = nms_points(np.c_[x, y], cur[r, c], 4.0)[:top]
    edt = ndi.distance_transform_edt(L["ocean"]) * L["dx"]
    out = []
    for i in keep:
        rr, cc = r[i], c[i]
        w = edt[max(0, rr - 8):rr + 9, max(0, cc - 8):cc + 9].max() * 2
        out.append(dict(kind="tidal race", x=round(float(x[i]), 1), y=round(float(y[i]), 1), land=land_name(L, rr, cc),
                        speed_ms=round(float(cur[rr, cc]), 1), knots=round(float(cur[rr, cc]) * 1.944, 0),
                        narrows_width_m=int(w), range_m=round(float(K["tide_range_spring"][rr, cc]), 1),
                        depth_m=int(-L["h"][rr, cc])))
    return out


def spits(L, K, top=12):
    h, ocean, dx = L["h"], L["ocean"], L["dx"]
    land = ~ocean
    st4 = ndi.generate_binary_structure(2, 1)
    edge = land & ndi.binary_dilation(ocean, structure=st4)
    de, ds = K["wave_drift_e"], K["wave_drift_s"]
    q = np.hypot(de, ds)
    sand = K["sand_supply"] / 250.0
    cand = edge & (q > 3e4) & (sand > 0.3)
    r, c = np.nonzero(cand)
    if len(r) > 60000:
        sel = np.argsort(-(q[r, c] * sand[r, c]))[:60000]
        r, c = r[sel], c[sel]
    dist_land = ndi.distance_transform_edt(ocean) * dx
    ny, nx = h.shape
    res = []
    for rr, cc in zip(r, c):
        ve, vs = de[rr, cc] / q[rr, cc], ds[rr, cc] / q[rr, cc]
        ok = False
        L_sh = 0.0
        hit = None
        for s in np.arange(dx, 12000, dx):
            pr, pc = int(round(rr + vs * s / dx)), int(round(cc + ve * s / dx))
            if not (0 <= pr < ny and 0 <= pc < nx):
                break
            if not ocean[pr, pc]:
                if ok:
                    hit = s
                    break
                if s > 600:
                    break
                continue
            if s >= 500 and not ok:
                if dist_land[pr, pc] > 200 and -h[pr, pc] < 12:
                    ok = True
                elif s > 900:
                    break
            if ok:
                if -h[pr, pc] > 15:
                    break
                L_sh = s
        if not ok or L_sh < 800:
            continue
        rng = float(K["tide_range_spring"][rr, cc])
        supply_len = 9000.0 * float(sand[rr, cc]) * min(1.0, q[rr, cc] / 2e5) ** 0.5
        length = min(L_sh, supply_len, 12000.0)
        kind = "spit"
        if hit is not None and length >= hit - 400:
            if rng < 1.0:
                kind, length = "bay barrier (closes a lagoon)", hit
            else:
                kind, length = "spit (tide keeps an inlet open)", max(0.0, hit - 300.0)
        if length < 800:
            continue
        x, y = xy_of(L, rr, cc)
        bearing = float(np.degrees(np.arctan2(ve, -vs)) % 360)
        res.append(dict(kind=kind, x=round(float(x), 1), y=round(float(y), 1), land=land_name(L, rr, cc),
                        length_km=round(length / 1000, 1), grows_towards_deg=int(bearing), drift_m3yr=int(q[rr, cc]),
                        new_land_km2=round(length * 150 / 1e6, 2), range_m=round(rng, 1),
                        score=float(q[rr, cc] * sand[rr, cc] * length)))
    xy = np.array([[d["x"], d["y"]] for d in res]) if res else np.zeros((0, 2))
    keep = nms_points(xy, np.array([d["score"] for d in res]), 4.0)[:top] if res else []
    return [res[i] for i in keep]


def islands(L, K, top=12):
    """Tombolos, salients and tidal islands."""
    h, ocean, dx = L["h"], L["ocean"], L["dx"]
    land = ~ocean
    lab, n = ndi.label(land)
    area = np.bincount(lab.ravel(), minlength=n + 1) * dx * dx / 1e6
    big = (area >= 20.0)
    big[0] = False
    main = big[lab]
    isl_ids = np.flatnonzero((area >= 0.03) & (area <= 3.0))
    isl_ids = isl_ids[isl_ids > 0]
    d_main, (mr, mc) = ndi.distance_transform_edt(~main, return_indices=True)
    d_main = d_main * dx
    sl = ndi.find_objects(lab)
    depth = np.where(ocean, -h, 0.0)
    rng = K["tide_range_spring"]
    # minimax gap depth: lowest water depth t at which island and mainland join through water no deeper than t
    gap = np.full(n + 1, np.inf)
    for t in (0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0):
        lt, _ = ndi.label(land | (depth <= t))
        mains = np.unique(lt[main])
        conn = np.isin(lt, mains)
        ids = np.unique(lab[conn & land & ~main])
        newly = ids[np.isinf(gap[ids])]
        gap[newly] = t
    res = []
    for i in isl_ids:
        s = sl[i - 1]
        m = lab[s] == i
        rr, cc = np.nonzero(m)
        rr, cc = rr + s[0].start, cc + s[1].start
        X = float(d_main[rr, cc].min())
        if X > 4000 or X <= dx:
            continue
        j = np.argmin(d_main[rr, cc])
        Ls = max(np.ptp(rr), np.ptp(cc)) * dx + dx
        g = gap[i]
        r0, c0 = rr[j], cc[j]
        R = float(rng[r0, c0])
        P = float(K["wave_power_kw"][r0, c0])
        sand = float(K["sand_supply"][r0, c0]) / 250
        x, y = xy_of(L, int(rr.mean()), int(cc.mean()))
        if g <= 0.45 * R:
            kind = "tidal island (walk out at low springs)"
        elif Ls / X >= 1.0 and g <= 8 and P > 1.0 and sand > 0.15:
            kind = "tombolo"
        elif Ls / X >= 0.5 and g <= 12 and P > 1.0 and sand > 0.15:
            kind = "salient (a sand tongue towards the island)"
        else:
            continue
        res.append(dict(kind=kind, x=round(float(x), 1), y=round(float(y), 1), land=land_name(L, int(rr.mean()), int(cc.mean())),
                        island_km2=round(float(area[i]), 2), gap_m=int(X), island_length_m=int(Ls),
                        gap_depth_m=float(g) if np.isfinite(g) else None, range_m=round(R, 1), sand=round(sand, 2),
                        new_land_km2=round(X * 200 / 1e6, 2) if kind == "tombolo" else 0.0,
                        score=(Ls / X) * (1 + sand) + 10 * float(area[i]) + (1 if kind.startswith("tidal") else 0)))
    res.sort(key=lambda d: -d["score"])
    return res[:top]


def patches(L, K, key_or_share, label, thresh, top=6, min_km2=0.05, extra=None):
    dx = L["dx"]
    names = [str(s) for s in K["class_names"]]
    if key_or_share in names:
        v = K["shares"][names.index(key_or_share)] / 250.0
    else:
        v = K[key_or_share].astype(np.float32)
        if v.dtype != np.float32 or v.max() > 1.5:
            v = v / 250.0 if K[key_or_share].dtype == np.uint8 else v
    m = ndi.binary_closing(v > thresh, iterations=2)
    lab, n = ndi.label(m)
    if n == 0:
        return []
    area = ndi.sum(np.ones_like(v), lab, np.arange(1, n + 1)) * dx * dx / 1e6
    mass = ndi.sum(v, lab, np.arange(1, n + 1)) * dx * dx / 1e6
    order = np.argsort(-mass)
    res = []
    for k in order[:top]:
        if area[k] < min_km2:
            continue
        rr, cc = np.nonzero(lab == k + 1)
        x, y = xy_of(L, int(rr.mean()), int(cc.mean()))
        d = dict(kind=label, x=round(float(x), 1), y=round(float(y), 1), land=land_name(L, int(rr.mean()), int(cc.mean())),
                 area_km2=round(float(mass[k]), 2), extent_km=round(float(max(np.ptp(rr), np.ptp(cc)) * dx / 1000 + dx / 1000), 1))
        if extra:
            d.update(extra(rr, cc))
        res.append(d)
    return res


def mouths_ranked(K):
    ml = json.loads(str(K["mouths_json"]))
    return ml


def main(argv):
    cfg = C.load_cfg()
    L, K = load()
    F = {}
    F["races"] = races(L, K, cfg)
    print(f"races {len(F['races'])}", flush=True)
    F["spits"] = spits(L, K)
    print(f"spits {len(F['spits'])}", flush=True)
    F["islands"] = islands(L, K)
    print(f"islands {len(F['islands'])}", flush=True)
    fl = K["tidal_flat_width_m"].astype(np.float32)
    F["flats"] = patches(L, K, "tidal_flat", "tidal flats", 0.3, extra=lambda r, c: {"widest_m": int(fl[r, c].max())})
    F["marsh"] = patches(L, K, "salt_marsh", "salt marsh", 0.3)
    F["mangrove"] = patches(L, K, "mangrove", "mangrove", 0.3)
    F["dunes"] = patches(L, K, "dune", "dune field", 0.3, extra=lambda r, c: {"belt_km": round(float(K["dune_belt_m"][r, c].astype(np.float32).max()) / 1000, 1)})
    F["barriers"] = patches(L, K, "barrier", "barrier beach and lagoon candidate", 0.3)
    F["skerries"] = patches(L, K, "skerry", "skerry coast", 0.2)
    F["stacks"] = patches(L, K, "stacks", "sea stacks and arches", 0.3)
    pw = K["wave_power_kw"]
    sb = K["shares"][C.CLASSES.index("sand_beach")] / 250.0
    surf = (sb * np.clip(pw / 20.0, 0, 1.5)).astype(np.float32)
    K["_surf"] = surf
    F["surf"] = patches(L, K, "_surf", "surf beach", 0.35, extra=lambda r, c: {"wave_m": round(float(K["wave_hs_mean"][r, c].mean()), 1),
                                                                              "power_kw": int(pw[r, c].mean())})
    ml = mouths_ranked(K)
    F["mouths"] = sorted(ml, key=lambda m: -m["flow_m3s"])
    for k, v in F.items():
        for d in v:
            d.pop("score", None)
    with open(OUT / "features.json", "w") as f:
        json.dump(F, f, indent=1, default=float)
    lines = []
    for k, v in F.items():
        lines.append(f"== {k}")
        for d in v[:15]:
            lines.append("  " + ", ".join(f"{a}={b}" for a, b in d.items()))
    open(OUT / "features.txt", "w").write("\n".join(lines))
    print("\n".join(lines))


if __name__ == "__main__":
    main(sys.argv[1:])
