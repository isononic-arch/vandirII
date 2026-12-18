"""Numbers for the New Vanton strait, mouth and farmland proposal (18 December). PROPOSAL.

    python3 studies/layout/new_vanton_strait/measure.py out/planet/L0_64_northwest.npz [--json PATH]

Everything is in world km (x east, y south) on a 64 m region run. What it measures:
- the harbour as studies/layout/outer_shapes/west_measure.py does (length, narrows, basin, depths, city land), plus
  the depth at the narrows, depths every km along the channel, and the city peninsula's height;
- the strait: the water route from the basin's head to the bay east of the horn, its length, its width every 0.25 km,
  the narrowest place (the pinch) and its depths; if there is no water route, the lowest pass on the drawn line;
- exit bearings: the compass bearing of each km of the route from the narrows out to open sea, and whether a sailing
  ship can leave on one tack with the wind from the north-west (no heading closer than 65 degrees to the wind, so
  headings 020 to 250 only), by the main channel and by the sound behind the big island;
- fetch at the city: open water upwind of the city's shore, degree by degree, and the wave height in a 20 m/s gale by
  the same fetch-limited rule as studies/harbour (H = 0.0016 U sqrt(F / g));
- flat ground (slope under 5%, under 150 m) by area, with its rain, near the city and on the inner-sea side;
- West's land, the horn's land (an island once the strait is open), and the rivers entering the harbour.
"""
from __future__ import annotations

import argparse
import json
import sys

import numpy as np
from matplotlib.path import Path
from scipy import ndimage as ndi
from skimage import graph

sys.path.insert(0, ".")
from studies.layout.outer_shapes import west_measure as wm      # noqa: E402

NARROWS = (-81.9, -29.3)            # the narrows through the granite ridge (design point)
NARROWS_WEST = (-83.3, -29.9)       # the west mouth of the narrows, where the outer channel begins
BASIN_HEAD = (-76.2, -28.9)         # head of the basin (west_measure.HEAD)
STRAIT_START = (-77.6, -29.8)       # in the basin, by its north-east corner, where the strait leaves it (PROPOSAL)
STRAIT_END = (-69.0, -35.8)         # the bay east of the horn, the strait's inner-sea end (PROPOSAL)
OPEN_SEA = (-100.0, -30.0)          # open ocean well outside the outer bay
SOUND_N = (-86.0, -42.5)            # the north end of the sound behind the big island
HORN = (-77.0, -38.5)               # a point on the horn
WEST_PT = (-60.0, -25.0)            # a point on West's main body
WIND_FROM, CLOSEST = 315.0, 65.0    # north-west wind; a square-rigger or early schooner sails no closer than this
CITY_ZONE = (-88.0, -70.0, -34.0, -20.0)   # "near the city": West's ocean side round the harbour
SOUTH_LOW = (-86.0, -72.0, -28.6, -21.0)   # the wet lowland south of the harbour
INNER = (-66.0, -48.0, -37.0, -19.0)       # the inner-sea side of West (the dry lowland)


def bearing(dxe, dys):
    """Compass bearing of a move dxe east, dys south."""
    return float(np.degrees(np.arctan2(dxe, -dys)) % 360)


def off_wind(b):
    d = abs((b - WIND_FROM + 180) % 360 - 180)
    return d


class R(wm.Run):
    def __init__(self, path):
        super().__init__(path)
        self.rain = self.d["rain"]
        self.q = self.d["q"]

    def window(self, box):
        r0, c0 = self.rc(box[0], box[2])
        r1, c1 = self.rc(box[1], box[3])
        return slice(max(r0, 0), min(r1, self.h.shape[0])), slice(max(c0, 0), min(c1, self.h.shape[1]))

    def xy(self, r, c):
        return self.x0 + (c + 0.5) * self.dx, self.z0 + (r + 0.5) * self.dx

    def grid(self, sl):
        ys = self.z0 + (np.arange(sl[0].start, sl[0].stop) + 0.5) * self.dx
        xs = self.x0 + (np.arange(sl[1].start, sl[1].stop) + 0.5) * self.dx
        return np.meshgrid(xs, ys)


def snap(mask, p):
    if mask[p]:
        return p
    rr, cc = np.nonzero(mask)
    k = np.argmin((rr - p[0]) ** 2 + (cc - p[1]) ** 2)
    return int(rr[k]), int(cc[k])


def route(run, a, b, box, wide_power=1.5):
    """Water route from a to b (world km) through the middle of the water; None if they are not joined by water."""
    sl = run.window(box)
    sea = run.ocean[sl]
    dt = ndi.distance_transform_edt(sea) * run.dx
    r0, c0 = sl[0].start, sl[1].start
    pa, pb = run.rc(*a), run.rc(*b)
    pa, pb = snap(sea, (pa[0] - r0, pa[1] - c0)), snap(sea, (pb[0] - r0, pb[1] - c0))
    lab, _ = ndi.label(sea, structure=np.ones((3, 3)))
    if lab[pa] != lab[pb]:
        return None
    cost = np.where(sea, 1.0 / np.maximum(dt, run.dx) ** wide_power, 1e6)
    path, _ = graph.route_through_array(cost, pa, pb, fully_connected=True, geometric=True)
    path = np.array(path)
    s = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(path, axis=0).T))]) * run.dx
    X, Y = run.grid(sl)
    return dict(path=path, s=s, width=2 * dt[path[:, 0], path[:, 1]], depth=-run.h[sl][path[:, 0], path[:, 1]],
                x=X[path[:, 0], path[:, 1]], y=Y[path[:, 0], path[:, 1]], sl=sl, sea=sea, dt=dt)


def basin_window(ref_path):
    """The basin as the reference run (before the proposal) draws it, widened by 0.25 km: water east of the narrows in
    it is counted as the basin, so water the strait adds beyond the old shore is not."""
    ref = R(ref_path)
    box = (-81.0, -74.5, -32.5, -27.0)
    sl = ref.window(box)
    sea = ref.ocean[sl]
    X, _ = ref.grid(sl)
    lab, _ = ndi.label(sea & (X > -80.9))
    r, c = ref.rc(-78.5, -29.5)
    m = lab == lab[r - sl[0].start, c - sl[1].start]
    return box, ndi.binary_dilation(m, iterations=4)


def harbour(run, ref=None):
    out = wm.harbour(run)
    if ref is not None:
        box, win = ref
        sl = run.window(box)
        out["basin_in_old_shore_km2"] = round(float((run.ocean[sl] & win).sum() * run.dx ** 2), 1)
    rt = route(run, wm.MOUTH, wm.HEAD, (-90, -72, -36, -22))
    if rt is not None:
        k = int(np.argmin(np.hypot(rt["x"] - out["narrows_xy"][0], rt["y"] - out["narrows_xy"][1])))
        out["narrows_depth_m"] = round(float(rt["depth"][max(0, k - 2): k + 3].max()), 0)
        out["depth_every_km_m"] = [round(float(np.interp(t, rt["s"], rt["depth"])), 0) for t in np.arange(0, rt["s"][-1], 1.0)]
    sl = run.window((-86, -78, -34, -29))
    X, Y = run.grid(sl)
    inside = Path(wm.CITY).contains_points(np.stack([X.ravel(), Y.ravel()], 1)).reshape(X.shape) & ~run.ocean[sl]
    hh = run.h[sl][inside]
    out["city_height_m"] = dict(median=round(float(np.median(hh)), 0), max=round(float(hh.max()), 0)) if hh.size else None
    return out


def strait(run, a=STRAIT_START, b=STRAIT_END, ref=None):
    """The strait: the water route from the basin's north-east corner to the bay east of the horn. The strait proper is
    the part of the route outside the basin's old shore (ref) and narrower than 1.5 km before it opens into the bay."""
    box = (min(a[0], b[0]) - 3, max(a[0], b[0]) + 3, min(a[1], b[1]) - 3, max(a[1], b[1]) + 3)
    rt = route(run, a, b, box, wide_power=1.0)
    if rt is None:                                   # closed: the lowest pass between the two waters (minimax over the ground)
        sl = run.window(box)
        h = np.maximum(run.h[sl], 0)
        sea = run.ocean[sl]
        r0, c0 = sl[0].start, sl[1].start
        lab, _ = ndi.label(sea, structure=np.ones((3, 3)))
        pa, pb = run.rc(*a), run.rc(*b)
        la = lab[snap(sea, (pa[0] - r0, pa[1] - c0))]
        lb = lab[snap(sea, (pb[0] - r0, pb[1] - c0))]
        lo, hi = 0.0, float(h.max())
        while hi - lo > 1.0:                         # the lowest level at which the two waters join over ground
            mid = 0.5 * (lo + hi)
            l2, _ = ndi.label(sea | (h <= mid), structure=np.ones((3, 3)))
            if np.intersect1d(np.unique(l2[lab == la]), np.unique(l2[lab == lb])).size:
                hi = mid
            else:
                lo = mid
        return dict(open=False, lowest_pass_m=round(hi, 0))
    s, w, d = rt["s"], rt["width"], rt["depth"]
    inb = np.zeros(len(s), bool)
    if ref is not None:
        rbox, win = ref
        rs = run.window(rbox)
        rr = rt["path"][:, 0] + rt["sl"][0].start - rs[0].start
        cc = rt["path"][:, 1] + rt["sl"][1].start - rs[1].start
        ok = (rr >= 0) & (rr < win.shape[0]) & (cc >= 0) & (cc < win.shape[1])
        inb[ok] = win[rr[ok], cc[ok]]
    i0 = int(np.argmax(~inb))
    wide = (w >= 1.5) & (np.arange(len(s)) > i0)
    i1 = int(np.argmax(wide)) - 1 if wide.any() else len(s) - 1
    seg = slice(i0, i1 + 1)
    k = i0 + int(np.argmin(w[seg]))
    legs = []
    for t in np.arange(s[i0], s[i1], 1.0):
        j0, j1 = np.searchsorted(s, t), min(np.searchsorted(s, t + 1.0), len(s) - 1)
        legs.append(round(bearing(rt["x"][j1] - rt["x"][j0], rt["y"][j1] - rt["y"][j0])))
    return dict(open=True, length_km=round(float(s[i1] - s[i0]), 1),
                width_every_500m_km=[round(float(np.interp(t, s, w)), 2) for t in np.arange(s[i0], s[i1], 0.5)],
                width_median_km=round(float(np.median(w[seg])), 2), width_range_km=[round(float(np.percentile(w[seg], 10)), 2), round(float(np.percentile(w[seg], 90)), 2)],
                pinch_km=round(float(w[k]), 2), pinch_cells=int(round(w[k] / run.dx)), pinch_xy=[round(float(rt["x"][k]), 1), round(float(rt["y"][k]), 1)],
                depth_every_500m_m=[round(float(np.interp(t, s, d)), 0) for t in np.arange(s[i0], s[i1], 0.5)],
                depth_median_m=round(float(np.median(d[seg])), 0), depth_min_m=round(float(d[seg].min()), 0),
                depth_max_m=round(float(d[seg].max()), 0), leg_bearings=legs,
                route=[[round(float(x), 2), round(float(y), 2)] for x, y in zip(rt["x"][seg][::4], rt["y"][seg][::4])])


def one_tack(run, start, box, goal_open_km=4.0, radius_km=0.5):
    """Can a ship leave from `start` (any water within radius_km of it) to open sea on one tack, headings 135 to 250 only
    (wind 315, no closer than 65 degrees, wind always on the starboard side), in water at least 3 cells wide? Moves
    are straight runs of up to 5 cells in any of 80 directions (the westernmost allowed is 248 degrees). Returns the
    headings used on the shortest such route and its length."""
    from collections import deque
    sl = run.window(box)
    sea = run.ocean[sl]
    dt = ndi.distance_transform_edt(sea) * run.dx
    ok = sea & (dt >= 1.5 * run.dx)
    goal = ok & (dt >= goal_open_km)
    X, Y = run.grid(sl)
    src = ok & (np.hypot(X - start[0], Y - start[1]) <= radius_km)
    moves = [(dr, dc) for dr in range(-5, 6) for dc in range(-5, 6) if (dr, dc) != (0, 0) and np.gcd(abs(dr), abs(dc)) == 1]
    allowed = []
    for dr, dc in moves:
        b = bearing(dc, dr)
        if off_wind(b) >= CLOSEST and 135 <= b <= WIND_FROM - CLOSEST:
            n = max(abs(dr), abs(dc))
            allowed.append((dr, dc, [(round(dr * t / n), round(dc * t / n)) for t in range(1, n)]))
    prev = {}
    dq = deque()
    for p in zip(*np.nonzero(src)):
        prev[p] = None
        dq.append(p)
    hit = None
    while dq:
        u = dq.popleft()
        if goal[u]:
            hit = u
            break
        for dr, dc, mid in allowed:
            v = (u[0] + dr, u[1] + dc)
            if not (0 <= v[0] < ok.shape[0] and 0 <= v[1] < ok.shape[1]) or v in prev or not ok[v]:
                continue
            if not all(ok[u[0] + a, u[1] + b] for a, b in mid):
                continue
            prev[v] = u
            dq.append(v)
    if hit is None:
        return dict(one_tack=False, reached_km2=round(len(prev) * run.dx ** 2, 1))
    pts = [hit]
    while prev[pts[-1]] is not None:
        pts.append(prev[pts[-1]])
    pts = np.array(pts[::-1])
    hd = [bearing(b[1] - a[1], b[0] - a[0]) for a, b in zip(pts[:-1], pts[1:])]
    return dict(one_tack=True, headings_used=sorted(set(round(h) for h in hd)), closest_to_wind_deg=round(min(off_wind(h) for h in hd)),
                length_km=round(float(np.hypot(*np.diff(pts, axis=0).T).sum() * run.dx), 1),
                route=[[round(float(X[tuple(q)]), 2), round(float(Y[tuple(q)]), 2)] for q in pts])


def exits(run):
    box = (-104, -76, -46, -18)
    out = {}
    rt = route(run, NARROWS, OPEN_SEA, box)
    if rt is not None:
        sea = rt["sea"]
        land_d = ndi.distance_transform_edt(sea) * run.dx
        legs = []
        for t in np.arange(0, rt["s"][-1], 1.0):
            j0, j1 = np.searchsorted(rt["s"], t), min(np.searchsorted(rt["s"], t + 1.0), len(rt["s"]) - 1)
            if land_d[tuple(rt["path"][j0])] > 4.0:
                break
            legs.append(round(bearing(rt["x"][j1] - rt["x"][j0], rt["y"][j1] - rt["y"][j0])))
        out["main_channel_leg_bearings"] = legs
        out["main_channel_closest_to_wind_deg"] = int(min(off_wind(b) for b in legs)) if legs else None
    ot = one_tack(run, NARROWS_WEST, box)
    out["route_one_tack"] = ot.pop("route", None)
    out["main_one_tack"] = ot
    rs = route(run, (-84.5, -33.5), SOUND_N, (-92, -80, -46, -30))
    out["sound_open"] = rs is not None
    if rs is not None:
        out["sound_min_width_km"] = round(float(rs["width"].min()), 2)
        b = bearing(rs["x"][-1] - rs["x"][0], rs["y"][-1] - rs["y"][0])
        out["sound_bearing"] = round(b)
    return out


def fetch(run, U=20.0):
    """Fetch at the city's shore: for each quay cell (city land touching water), the open water upwind on each
    bearing; reported for the north-west and for the worst bearing, with the open arc to the ocean."""
    box = (-104, -60, -48, -14)
    sl = run.window(box)
    sea = run.ocean[sl]
    X, Y = run.grid(sl)
    city = Path(wm.CITY).contains_points(np.stack([X.ravel(), Y.ravel()], 1)).reshape(X.shape) & ~sea
    quay = city & ndi.binary_dilation(sea)
    rr, cc = np.nonzero(quay)
    res = {}
    open_arc = set()
    for b in range(0, 360, 2):
        ux, uy = np.sin(np.radians(b)), -np.cos(np.radians(b))
        best = 0.0
        for r, c in zip(rr, cc):
            t = 1
            while True:
                y, x = int(round(r + uy * t)), int(round(c + ux * t))
                if not (0 <= y < sea.shape[0] and 0 <= x < sea.shape[1]):
                    open_arc.add(b); break
                if not sea[y, x]:
                    break
                if X[y, x] < -97:
                    open_arc.add(b); break
                t += 1
            best = max(best, (t - 1) * run.dx)
        res[b] = best
    wave = lambda F: 0.0016 * U * (F * 1000 / 9.81) ** 0.5
    worst = max((v, b) for b, v in res.items() if b not in open_arc) if len(open_arc) < 180 else (0, None)
    return dict(quay_cells=int(quay.sum()), nw_fetch_km=round(res[316] if 316 in res else res[314], 2),
                nw_wave_m=round(wave(res[316]), 2), open_arc_deg=sorted(open_arc), open_arc_count_deg=2 * len(open_arc),
                worst_enclosed=dict(bearing=worst[1], fetch_km=round(worst[0], 2), wave_m=round(wave(worst[0]), 2)))


QUAYS = (-82.6, -30.4)              # the city's harbour-side quays, on the channel just west of the narrows
DESTS = {"grain_shore": (-52.0, -31.0), "inner_sea_middle": (-30.0, -20.0), "open_ocean": (-100.0, -30.0)}


def sail_distance(run, a, b, box=(-108.0, -24.0, -60.0, -6.0), min_cells=2):
    """Shortest water route a -> b (km) through water at least min_cells wide, any heading (a ship may tack)."""
    sl = run.window(box)
    sea = run.ocean[sl]
    ok = sea & (ndi.distance_transform_edt(sea) >= 0.5 * min_cells)
    r0, c0 = sl[0].start, sl[1].start
    pa, pb = run.rc(*a), run.rc(*b)
    pa, pb = snap(ok, (pa[0] - r0, pa[1] - c0)), snap(ok, (pb[0] - r0, pb[1] - c0))
    lab, _ = ndi.label(ok, structure=np.ones((3, 3)))
    if lab[pa] != lab[pb]:
        return None, None
    path, cost = graph.route_through_array(np.where(ok, 1.0, 1e9), pa, pb, fully_connected=True, geometric=True)
    X, Y = run.grid(sl)
    path = np.array(path)
    return round(float(cost * run.dx), 1), path


def voyages(run):
    """Sailing distances from the quays, and the fault strait's narrowest point (found on the route to the north-west
    ocean through the strait between North and West)."""
    out = {k: sail_distance(run, QUAYS, v)[0] for k, v in DESTS.items()}
    # the fault strait between North and West: the widest-water route from the inner sea to the ocean north-west of West,
    # and its narrowest place between x -82 and -50
    rt = route(run, (-40.0, -40.0), (-100.0, -50.0), (-108.0, -24.0, -60.0, -30.0), wide_power=1.5)
    if rt is not None:
        m = (rt["x"] > -82) & (rt["x"] < -50)
        k = np.flatnonzero(m)[np.argmin(rt["width"][m])]
        p = (float(rt["x"][k]), float(rt["y"][k]))
        out["fault_strait_narrowest_xy"] = [round(p[0], 1), round(p[1], 1)]
        out["fault_strait_narrowest_km"] = round(float(rt["width"][k]), 2)
        out["fault_strait_narrowest"] = sail_distance(run, QUAYS, p)[0]
    return out


def strait_sailing(st):
    """Headings along the strait both ways against the 65 degree limit in a north-west (315) wind."""
    if not st.get("open"):
        return None
    out_legs = st["leg_bearings"]
    in_legs = [(b + 180) % 360 for b in out_legs]
    return dict(eastbound_headings=out_legs, eastbound_closest_to_wind=min(off_wind(b) for b in out_legs),
                westbound_headings=in_legs, westbound_closest_to_wind=min(off_wind(b) for b in in_legs),
                narrowest_km=st["pinch_km"], shallowest_m=st["depth_min_m"])


def anchorage(run, box=(-91.0, -83.0, -38.0, -27.0), U=20.0):
    """Anchoring ground in the outer bay: water 8 to 25 m deep whose fetch to the north-west is under 3 km (sheltered
    from the prevailing gale), its area, and the worst north-west wave on it."""
    sl = run.window((box[0] - 10, box[1], box[2] - 10, box[3]))
    sea = run.ocean[sl]
    h = run.h[sl]
    X, Y = run.grid(sl)
    inb = (X >= box[0]) & (X <= box[1]) & (Y >= box[2]) & (Y <= box[3])
    ux, uy = np.sin(np.radians(315)), -np.cos(np.radians(315))
    rr, cc = np.nonzero(sea & inb & (-h >= 8) & (-h <= 25))
    F = np.zeros(len(rr))
    for i, (r, c) in enumerate(zip(rr, cc)):
        t = 1
        while True:
            y, x = int(round(r + uy * t)), int(round(c + ux * t))
            if not (0 <= y < sea.shape[0] and 0 <= x < sea.shape[1]) or not sea[y, x]:
                break
            t += 1
        F[i] = (t - 1) * run.dx
    good = F < 3.0
    wave = lambda f: 0.0016 * U * (f * 1000 / 9.81) ** 0.5
    return dict(sheltered_8_25m_km2=round(float(good.sum() * run.dx ** 2), 1),
                worst_nw_wave_m=round(float(wave(F[good].max())), 2) if good.any() else None,
                centre_xy=[round(float(X[rr[good], cc[good]].mean()), 1), round(float(Y[rr[good], cc[good]].mean()), 1)] if good.any() else None)


def flat(run, box, under_m=150.0):
    sl = run.window(box)
    h = run.h[sl]
    land = ~run.ocean[sl] & (h > 0)
    gy, gx = np.gradient(h, run.dx * 1000)
    slope = np.hypot(gx, gy)
    f = land & (slope < 0.05) & (h < under_m)
    rain = run.rain[sl][f]
    return dict(km2=round(float(f.sum() * run.dx ** 2), 1), rain_m_median=round(float(np.median(rain)), 2) if rain.size else None,
                rain_m_range=[round(float(np.percentile(rain, 10)), 2), round(float(np.percentile(rain, 90)), 2)] if rain.size else None)


def lands(run):
    box = (-100, -38, -48, -2)
    sl = run.window(box)
    land = ~run.ocean[sl]
    lab, _ = ndi.label(land)
    a = run.dx ** 2
    sizes = np.bincount(lab.ravel()) * a
    X, Y = run.grid(sl)

    def at(p):
        r, c = run.rc(*p)
        return lab[r - sl[0].start, c - sl[1].start]
    main = at(WEST_PT)
    north = Y < -44.5 - 0.0 * X                                   # the strait to North runs at about y -44 to -48 here
    westish = ~north | (X > -60)
    comps = np.unique(lab[westish & land])
    comps = comps[comps > 0]
    north_ids = set(np.unique(lab[(Y < -49) & land])) - {0}
    west_total = sum(sizes[i] for i in comps if i not in north_ids)
    horn = at(HORN)
    return dict(west_main_km2=round(float(sizes[main]), 1), west_all_km2=round(float(west_total), 1),
                horn_is_island=bool(horn != main and horn != 0), horn_piece_km2=round(float(sizes[horn]), 1) if horn != main else None)


def rivers(run):
    """The rivers entering New Vanton's water (harbour, basin, strait) and the inner-sea side's biggest, from the river step."""
    return dict(harbour=river_mouths(run, (-89, -68, -33.5, -26))[:6], inner_sea=river_mouths(run, (-70, -44, -40, -16))[:6])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("file")
    ap.add_argument("--json")
    ap.add_argument("--ref", default="out/nvs/base_s0.npz", help="run before the proposal, for the basin's old shore")
    a = ap.parse_args(argv)
    run = R(a.file)
    ref = basin_window(a.ref)
    st = strait(run, ref=ref)
    out = dict(harbour=harbour(run, ref), strait=st, strait_sailing=strait_sailing(st), voyages=voyages(run), exits=exits(run), fetch=fetch(run),
               anchorage=anchorage(run), flat_near_city=flat(run, CITY_ZONE), flat_south_lowland=flat(run, SOUTH_LOW), flat_inner_sea=flat(run, INNER),
               lands=lands(run), rivers=rivers(run))
    print(json.dumps(out, indent=1))
    if a.json:
        json.dump(out, open(a.json, "w"), indent=1)



def river_mouths(run, box=(-90, -60, -38, -18)):
    """Rivers drawn by the river step (vectors riv_*) whose last point lies in the box: mouth x, y, width and flow."""
    d = run.d
    x, y, w, q, ln = d["riv_x"] / 1000, d["riv_y"] / 1000, d["riv_width"], d["riv_q"], d["riv_line"]
    out = []
    par = d["riv_parent"]
    for i in np.unique(ln):
        if i < len(par) and par[i] >= 0:              # a tributary: it ends where it joins its parent
            continue
        m = np.flatnonzero(ln == i)
        j = m[-1]
        if box[0] <= x[j] <= box[1] and box[2] <= y[j] <= box[3] and w[j] >= 3 and q[j] > 0:
            out.append(dict(x=round(float(x[j]), 2), y=round(float(y[j]), 2), width_m=round(float(w[j]), 1), flow_m3s=round(float(q[j]), 2)))
    return sorted(out, key=lambda r: -r["width_m"])


if __name__ == "__main__":
    main()
