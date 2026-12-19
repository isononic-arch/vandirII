"""Measures of ice forms, the same code for our 8 m ground and for the real yardsticks (PROPOSAL, iteration 6).

    python3 -m studies.iceforms.measure real                  ->  out/iceforms/real_numbers.json
    python3 -m studies.iceforms.measure tile FILE.npz [x0,x1,y0,y1]

Every measure works on a height raster at 8 m with a sea mask. Lakes on real ground are read from the elevation model as
flat water (connected cells whose height varies by under 0.3 m over 3 x 3 cells, at least 2,000 m2); on ours they are
given as a mask.

- troughs: cross-sections across the big ice-cut valleys (drainage over 5 km2, 600 m or more of relief within 1.5 km),
  every 400 m along the axis: floor width, depth to the lower shoulder, width at the shoulders, wall angle (mean between
  10 and 90 % of the wall's height), steepest 48 m of wall, and the shape exponent b of height ~ distance^b (1 a V, 2 a U).
- steps: hanging valleys. On tributaries of 0.3 to 30 km2 that join a valley at least five times larger, the drop over the
  steepest 400 m within 2 km of the junction, kept where it falls more than 100 m (a step, not a slope).
- plateau: ground above the 60th height percentile of the land whose slope over 500 m is under 8 degrees: lake share, the
  knob relief (rms of the ground minus its 150 m smoothing, off lakes), and closed hollows deeper than 2 m per km2.
- bare: share of land steeper than 42 degrees over 8 m (the soil stage's wall angle on hard rock).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from skimage.morphology import reconstruction

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "iceforms"
DX = 8.0


# ---------------------------------------------------------------- water and drainage

def flat_lakes(h, sea, dx=DX, tol=0.3, min_m2=2000.0):
    """Lakes in a real elevation model: flat, connected, on land."""
    rng = ndi.maximum_filter(h, 3) - ndi.minimum_filter(h, 3)
    flat = (rng < tol) & ~sea & (h > 0.5)
    lab, n = ndi.label(flat)
    if not n:
        return flat
    area = ndi.sum(np.ones_like(h), lab, np.arange(1, n + 1)) * dx * dx
    return np.isin(lab, np.arange(1, n + 1)[area >= min_m2])


def fill(z, outlet):
    seed = np.where(outlet, z, z.max() + 1)
    return reconstruction(seed, z, method="erosion")


D8 = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]


def accumulate_fast(recv, zf, dx):
    """Drainage area in m2, passed down the receivers one generation of sources at a time."""
    a = np.full(zf.size, dx * dx)
    indeg = np.bincount(recv[recv >= 0], minlength=zf.size)
    front = np.flatnonzero(indeg == 0)
    acc = a
    while front.size:
        rr = recv[front]
        ok = rr >= 0
        np.add.at(acc, rr[ok], acc[front[ok]])
        np.subtract.at(indeg, rr[ok], 1)
        cand = np.unique(rr[ok])
        front = cand[indeg[cand] == 0]
    return acc.reshape(zf.shape)


def drainage(h, sea, dx=DX):
    from sim.iceforms import flow
    return flow(h, sea, dx)


def flow_recv(h, sea, dx=DX):
    """Receivers by steepest descent on the depression-filled surface, flats drained along the shortest way to a lower
    edge (a breadth-first distance inside each flat)."""
    out = sea.copy()
    out[0], out[-1], out[:, 0], out[:, -1] = True, True, True, True
    z = np.where(sea, np.minimum(h, 0), h).astype(np.float64)
    zf = fill(z, out)
    ny, nx = z.shape
    idx = np.arange(z.size).reshape(z.shape)
    zp = np.pad(zf, 1, constant_values=np.inf)
    ip = np.pad(idx, 1, constant_values=-1)
    best = np.zeros(z.shape)
    recv = np.full(z.shape, -1, np.int64)
    for dr, dc in D8:
        nb = zp[1 + dr: 1 + dr + ny, 1 + dc: 1 + dc + nx]
        s = (zf - nb) / (dx * np.hypot(dr, dc))
        better = s > best
        best = np.where(better, s, best)
        recv = np.where(better, ip[1 + dr: 1 + dr + ny, 1 + dc: 1 + dc + nx], recv)
    recv[out] = -1
    stuck = (recv < 0) & ~out
    it = 0
    while stuck.any() and it < 5000:                 # grow drainage into flats one ring at a time
        it += 1
        done = ~stuck
        dp = np.pad(done, 1, constant_values=False)
        progressed = False
        for dr, dc in D8:
            nb_done = dp[1 + dr: 1 + dr + ny, 1 + dc: 1 + dc + nx]
            nb_z = zp[1 + dr: 1 + dr + ny, 1 + dc: 1 + dc + nx]
            ok = stuck & nb_done & (np.abs(nb_z - zf) < 1e-6)
            if ok.any():
                recv = np.where(ok, ip[1 + dr: 1 + dr + ny, 1 + dc: 1 + dc + nx], recv)
                stuck &= ~ok
                progressed = True
        if not progressed:
            break
    return recv.ravel(), None, zf


# ---------------------------------------------------------------- troughs

def trough_sections(h, sea, area, dx=DX, step_m=400.0, half_m=2500.0, min_area=5e6, min_relief=600.0, lake=None):
    """Cross-sections of big ice-cut valleys. Water (sea or lake) is read as a flat floor at its surface."""
    z = np.where(sea, 0.0, h)
    r = int(1500 / dx)
    relief = ndi.maximum_filter(z, 2 * r + 1) - z
    axis = (area >= min_area) & (relief >= min_relief)
    # the valley's direction: the principal direction of the axis cells in a 1.2 km window
    pts = np.argwhere(axis)
    rng = np.random.default_rng(0)
    if len(pts) == 0:
        return []
    # thin the points to one per step_m
    keep = []
    taken = np.zeros(z.shape, bool)
    rr = int(step_m / dx / 2)
    for p in pts[rng.permutation(len(pts))]:
        if taken[p[0], p[1]]:
            continue
        keep.append(p)
        taken[max(p[0] - rr, 0): p[0] + rr + 1, max(p[1] - rr, 0): p[1] + rr + 1] = True
    w = int(600 / dx)
    out = []
    n = int(half_m / dx)
    tt = np.arange(-n, n + 1)
    for (i, j) in keep:
        sl = axis[max(i - w, 0): i + w + 1, max(j - w, 0): j + w + 1]
        q = np.argwhere(sl).astype(float)
        if len(q) < 5:
            continue
        q -= q.mean(0)
        ev, evec = np.linalg.eigh(q.T @ q)
        along = evec[:, 1]                     # (drow, dcol) of the axis
        acr = np.array([-along[1], along[0]])
        R = i + tt * acr[0]
        C = j + tt * acr[1]
        if R.min() < 0 or C.min() < 0 or R.max() > z.shape[0] - 1 or C.max() > z.shape[1] - 1:
            continue
        prof = ndi.map_coordinates(z, [R, C], order=1)
        s = section_shape(prof, dx)
        if s:
            s.update(row=int(i), col=int(j), water=bool(sea[i, j] or (lake is not None and lake[i, j])))
            out.append(s)
    return out


def section_shape(prof, dx):
    n = len(prof) // 2
    c = n - 20 + int(np.argmin(prof[n - 20: n + 21]))          # the floor near the axis
    zmin = prof[c]
    left, right = prof[:c + 1][::-1], prof[c:]
    if len(left) < 10 or len(right) < 10:
        return None
    # shoulder: the highest point before the profile falls again by 100 m (or the end)
    def shoulder(side):
        m = np.maximum.accumulate(side)
        drop = m - side
        stop = np.argmax(drop > 100) if (drop > 100).any() else len(side)
        k = int(np.argmax(side[:max(stop, 2)]))
        return k, side[k]
    kl, zl = shoulder(left)
    kr, zr = shoulder(right)
    depth = min(zl, zr) - zmin
    if depth < 300:
        return None
    width = (kl + kr) * dx
    floor_w = (np.argmax(left > zmin + 0.05 * depth) + np.argmax(right > zmin + 0.05 * depth)) * dx
    walls, bs, steep = [], [], []
    for side, k in ((left, kl), (right, kr)):
        hz = side[:k + 1] - zmin
        top = hz[-1]
        x = np.arange(len(hz)) * dx
        a, b_ = np.argmax(hz > 0.1 * top), np.argmax(hz > 0.9 * top)
        if b_ > a:
            walls.append(np.degrees(np.arctan((hz[b_] - hz[a]) / ((b_ - a) * dx))))
        sel = (hz > 0.02 * top) & (hz < 0.95 * top) & (x > 0)
        if sel.sum() > 5:
            bs.append(np.polyfit(np.log(x[sel]), np.log(hz[sel]), 1)[0])
        g = np.abs(np.diff(side[:k + 1])) / dx
        if len(g) > 6:
            steep.append(np.degrees(np.arctan(np.convolve(g, np.ones(6) / 6, "valid").max())))
    if not walls or not bs:
        return None
    return dict(depth=float(depth), width=float(width), floor_w=float(floor_w), form_ratio=float(depth / max(width, 1)),
                wall_deg=float(np.mean(walls)), steep48_deg=float(np.mean(steep)) if steep else np.nan, b=float(np.mean(bs)))


# ---------------------------------------------------------------- hanging valleys

def steps(zf, recv, area, dx=DX, lo=3e5, hi=3e7, ratio=5.0, reach_m=2000.0, win_m=400.0, min_drop=100.0):
    """Hanging-valley steps: for every junction where a tributary of lo..hi m2 joins a stem at least `ratio` times larger,
    the largest drop over `win_m` along the tributary within `reach_m` upstream of the junction."""
    a = area.ravel()
    z = zf.ravel()
    ok = recv >= 0
    src = np.flatnonzero(ok)
    dst = recv[src]
    # junction cells: tributary cell i whose receiver r has area much larger than a[i] (and r gathers another branch)
    trib = src[(a[src] >= lo) & (a[src] <= hi) & (a[dst] >= ratio * a[src])]
    # walk upstream from each junction along the largest-area donor
    order = np.argsort(a[src])
    big = np.full(z.size, -1, np.int64)
    bigA = np.zeros(z.size)
    for i in src[order]:
        r = recv[i]
        if a[i] > bigA[r]:
            bigA[r], big[r] = a[i], i
    out = []
    nx = zf.shape[1]
    nwin = int(win_m / dx)
    for t in trib:
        path = [t]
        dist = [0.0]
        cur = t
        while dist[-1] < reach_m and big[cur] >= 0:
            nxt = big[cur]
            dr, dc = divmod(nxt, nx)
            r0, c0 = divmod(cur, nx)
            dist.append(dist[-1] + dx * np.hypot(dr - r0, dc - c0))
            path.append(nxt)
            cur = nxt
        zz = z[path]
        dd = np.array(dist)
        if len(zz) < 3:
            continue
        best = 0.0
        for k in range(len(zz)):
            j = np.searchsorted(dd, dd[k] + win_m)
            if j < len(zz):
                best = max(best, zz[j] - zz[k])
        if best >= min_drop:
            r0, c0 = divmod(t, nx)
            out.append(dict(drop=float(best), row=int(r0), col=int(c0), area_km2=float(a[t] / 1e6)))
    # one step per tributary: drop duplicates within 300 m
    out.sort(key=lambda s: -s["drop"])
    kept = []
    for s in out:
        if all(abs(s["row"] - k["row"]) * dx > 300 or abs(s["col"] - k["col"]) * dx > 300 for k in kept):
            kept.append(s)
    return kept


# ---------------------------------------------------------------- plateau

def plateau(h, sea, lake, dx=DX, pct=60, max_deg=8.0):
    land = ~sea
    z = np.where(sea, 0, h)
    zs = ndi.gaussian_filter(z, 250 / dx)
    gy, gx = np.gradient(zs, dx)
    sdeg = np.degrees(np.arctan(np.hypot(gx, gy)))
    hi = np.percentile(z[land], pct)
    m = land & (z >= hi) & (sdeg < max_deg)
    if m.sum() * dx * dx < 2e6:
        return dict(area_km2=float(m.sum() * dx * dx / 1e6))
    fine = z - ndi.gaussian_filter(z, 150 / dx)
    zf = fill(z, sea | np.pad(np.zeros((z.shape[0] - 2, z.shape[1] - 2), bool), 1, constant_values=True))
    hol = (zf - z > 2.0) & ~lake
    lab, n = ndi.label(hol & m)
    return dict(area_km2=float(m.sum() * dx * dx / 1e6), lake_share=float(lake[m].mean()),
                knob_rms_m=float(fine[m & ~lake].std()), hollows_per_km2=float(n / (m.sum() * dx * dx / 1e6)),
                lakes_per_km2=float(ndi.label(lake & m)[1] / (m.sum() * dx * dx / 1e6)), height_m=float(np.median(z[m])))


def bare(h, sea, lake=None, dx=DX, deg=42.0):
    land = ~sea
    if lake is not None:
        land &= ~lake
    gy, gx = np.gradient(np.where(sea, 0, h), dx)
    s = np.degrees(np.arctan(np.hypot(gx, gy)))
    return float((s[land] > deg).mean()), float(np.median(s[land]))


def summarise(rows, keys):
    out = {}
    for k in keys:
        v = np.array([r[k] for r in rows if np.isfinite(r.get(k, np.nan))])
        if v.size:
            out[k] = [round(float(x), 3) for x in np.percentile(v, [25, 50, 75])]
    out["n"] = len(rows)
    return out


def measure(h, sea, lake, dx=DX, forms=("troughs", "hanging", "plateau", "bare")):
    res = {}
    if "troughs" in forms or "hanging" in forms:
        recv, area, zf = drainage(h, sea, dx)
    if "troughs" in forms:
        secs = trough_sections(h, sea, area, dx, lake=lake)
        res["troughs"] = summarise(secs, ["depth", "width", "floor_w", "form_ratio", "wall_deg", "steep48_deg", "b"])
    if "hanging" in forms:
        st = steps(zf, recv, area, dx)
        res["hanging"] = dict(n=len(st), drops=[round(s["drop"]) for s in st[:40]],
                              per_100km2=round(len(st) / (h.size * dx * dx / 1e8), 2),
                              median=float(np.median([s["drop"] for s in st])) if st else None)
    if "plateau" in forms:
        res["plateau"] = {k: (round(v, 4) if isinstance(v, float) else v) for k, v in plateau(h, sea, lake, dx).items()}
    if "sharp" in forms or "bare" in forms:
        from sim.iceforms import sharpness
        res["sharp"] = dict(share_near_break=round(sharpness(h, sea, dx), 4))
    if "bare" in forms:
        b, med = bare(h, sea, lake, dx)
        res["bare"] = dict(over42=round(b, 4), median_slope=round(med, 1))
    return res


def main(args):
    if args[0] == "real":
        from studies.iceforms.places import PLACES
        from studies.iceforms.real import load
        res = {}
        for p in PLACES:
            if len(args) > 1 and p["name"] not in args[1:]:
                continue
            h, sea = load(p["name"])
            lake = flat_lakes(h, sea)
            res[p["name"]] = measure(h, sea, lake)
            print(p["name"], json.dumps(res[p["name"]]), flush=True)
        OUT.mkdir(parents=True, exist_ok=True)
        f = OUT / "real_numbers.json"
        old = json.loads(f.read_text()) if f.exists() else {}
        old.update(res)
        f.write_text(json.dumps(old, indent=1))
    elif args[0] == "tile":
        d = np.load(args[1])
        res = {}
        lake64 = d["lake64"] if "lake64" in d.files else ~d["ocean"] & (d["surf64"] - d["h64"] > 1.0)
        for key, lk, sf in (("h64", lake64, "surf64"), ("h", d["lake"], "surf")):
            h = np.where(lk, d[sf], d[key]).astype(np.float64)
            res[key] = measure(h, d["ocean"], lk)
            print(key, json.dumps(res[key]), flush=True)
        Path(args[1]).with_suffix(".measure.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1:])
