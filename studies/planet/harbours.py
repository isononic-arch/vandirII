"""Score every stretch of coast on the whole map as a harbour and city site.

    python3 -m studies.planet.harbours FILE [OUT_DIR]

FILE is a run under out/planet (for example out/planet/L0_64.npz). Pictures, sites.csv and ranks.txt go to OUT_DIR
(default out/harbours). Positions are world km (x east, y south). The study changes nothing in the run. See
studies/planet/harbours_README.md for the measures, the weights and the limits.

Work is done on a 128 m grid (2 x 2 cells of the 64 m run, water if two or more of the four are sea). Candidate
points are shore water cells, one per 6 x 6 block (about 770 m apart). Every distance is metres or km on the ground.
"""
from __future__ import annotations

import csv
import os
import sys

import numpy as np
from scipy import ndimage as ndi
from scipy.signal import fftconvolve
from scipy.spatial import cKDTree

YEAR = 3.156e7
NH = 32                                          # compass headings, 11.25 degrees apart
HEAD = np.arange(NH) * 360.0 / NH
GALE = 20.0                                      # m/s
G = 9.81
OPEN_FETCH = 120_000.0                           # a ray this long without land counts as open ocean
OPEN_FETCH_USED = 500_000.0                      # and is given this fetch in the wave formula
SHELTER_HS = 1.5                                 # water with a gale wave height at or under this is "sheltered"
NV_XY = (-79.5, -28.8)
APERTURE_M = 15_000.0                            # fetches longer than this need their neighbouring rays to agree
GATE_KM = 25.0                                   # exits are looked for within this sailing neighbourhood of the site
NV_PEN = 3.0                                     # km: New Vanton is the best site this close to its point
WEIGHTS = dict(shelter=0.18, depth=0.16, anchorage=0.08, access=0.08, ground=0.16, water=0.06,
               hinterland=0.12, position=0.10, climate=0.06)
MAIN_LANDS = ("north", "west", "east", "southwest", "south")


# ---------------------------------------------------------------------------------------------------- small formulas
def wind_from(lat):
    """Prevailing wind, the compass bearing it blows FROM: NW north of 37 N, ENE south of 29 N, blended between."""
    lat = np.asarray(lat, float)
    t = np.clip((lat - 29.0) / 8.0, 0.0, 1.0)
    e = (1 - t) * np.sin(np.radians(67.5)) + t * np.sin(np.radians(315.0))
    n = (1 - t) * np.cos(np.radians(67.5)) + t * np.cos(np.radians(315.0))
    return np.degrees(np.arctan2(e, n)) % 360.0


def hs_fetch(fetch_m, u=GALE):
    """Significant wave height (m) of a gale of u m/s over a fetch (m): CERC fetch-limited deep-water growth, capped at
    the fully developed sea 0.21 u^2/g."""
    f = np.asarray(fetch_m, float)
    return np.minimum(0.0016 * u * np.sqrt(np.maximum(f, 0.0) / G), 0.21 * u * u / G)


def angdiff(a, b):
    return np.abs((np.asarray(a) - np.asarray(b) + 180.0) % 360.0 - 180.0)


def effective_fetch(raw, open_mask):
    """Cosine-weighted mean of the rays within 45 degrees of each heading (the Shore Protection Manual way).
    raw: (n, NH) metres; open_mask: rays that reached OPEN_FETCH. Returns (n, NH)."""
    f = np.where(open_mask, OPEN_FETCH_USED, raw)
    # aperture rule: a long fetch only counts if the rays within 22.5 degrees of it are long too, so a gale sea cannot
    # run in along one thin ray through a narrows (waves spread out and fade behind a gap)
    nb = np.min([np.roll(f, m, axis=1) for m in range(-2, 3)], axis=0)
    f = np.where(f > APERTURE_M, nb, f)
    ms = np.arange(-(NH // 8), NH // 8 + 1)
    w = np.cos(np.radians(ms * 360.0 / NH))
    out = sum(wi * np.roll(f, -m, axis=1) for wi, m in zip(w, ms))
    return out / w.sum()


def hs_at(hs_by_heading, bearing):
    """Interpolate wave height by heading to any bearing. hs_by_heading: (n, NH); bearing: (n,)."""
    k = (np.asarray(bearing) % 360.0) / (360.0 / NH)
    k0 = np.floor(k).astype(int) % NH
    fr = k - np.floor(k)
    i = np.arange(len(k0))
    return hs_by_heading[i, k0] * (1 - fr) + hs_by_heading[i, (k0 + 1) % NH] * fr


def nms(xy, score, radius, order_mask=None):
    """Greedy best-first picks no closer than radius (km) to an earlier pick. Returns indices, best first."""
    idx = np.argsort(-score)
    if order_mask is not None:
        idx = idx[order_mask[idx]]
    pick = []
    px = np.zeros((0, 2))
    for i in idx:
        if len(pick) and np.min(np.hypot(px[:, 0] - xy[i, 0], px[:, 1] - xy[i, 1])) < radius:
            continue
        pick.append(i)
        px = np.vstack([px, xy[i]])
    return np.array(pick, int)


def clip01(a):
    return np.clip(a, 0.0, 1.0)


# ---------------------------------------------------------------------------------------------------- ray casting
def ray_fetch(water, rows, cols, dx, smax=OPEN_FETCH, phases=((1, 10_000.0), (2, 50_000.0), (6, OPEN_FETCH)), chunk=40_000):
    """Distance in metres from each point to the first land, along NH compass headings (0 = north, 90 = east).
    water: bool grid, True = sea; rows, cols: starting cells; dx: cell size m. Rays start at the cell centre and step
    one cell (then 2, then 6 cells) at a time; the coarse steps read a block majority so that thin islets are ignored.
    A ray that leaves the grid counts as open water. Returns (n, NH) float32; smax means open."""
    ny, nx = water.shape
    pools = {}
    for f, _ in phases:
        if f == 1:
            pools[1] = water
        else:
            py, px = -(-ny // f), -(-nx // f)
            pad = np.ones((py * f, px * f), np.float32)
            pad[:ny, :nx] = water
            pools[f] = pad.reshape(py, f, px, f).mean((1, 3)) >= 0.5
    rows = np.asarray(rows)
    cols = np.asarray(cols)
    n = len(rows)
    out = np.full((n, NH), smax, np.float32)
    ang = np.radians(HEAD)
    ddr, ddc = -np.cos(ang), np.sin(ang)
    for a in range(0, n, chunk):
        b = min(n, a + chunk)
        m = b - a
        ids = np.arange(m * NH)
        r0 = np.repeat(rows[a:b], NH).astype(np.float32)
        c0 = np.repeat(cols[a:b], NH).astype(np.float32)
        dr = np.tile(ddr, m).astype(np.float32)
        dc = np.tile(ddc, m).astype(np.float32)
        res = np.full(m * NH, smax, np.float32)
        s = 0.0
        for f, upto in phases:
            step = f * dx
            while s + step <= upto and len(ids):
                s += step
                pool = pools[f]
                r = np.rint(r0 + dr * (s / dx)).astype(np.int32)
                c = np.rint(c0 + dc * (s / dx)).astype(np.int32)
                inb = (r >= 0) & (r < ny) & (c >= 0) & (c < nx)
                hit = np.zeros(len(ids), bool)
                hit[inb] = ~pool[r[inb] // f, c[inb] // f]
                res[ids[hit]] = max(s - step / 2, dx / 2)
                keep = inb & ~hit
                ids, r0, c0, dr, dc = ids[keep], r0[keep], c0[keep], dr[keep], dc[keep]
        out[a:b] = res.reshape(m, NH)
    return out


# ---------------------------------------------------------------------------------------------------- approach channel
def approach(h, water, rows, cols, dx, open_km=8.0, link_m=1000.0,
             depths=(3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40), widths=(1.0, 1.42, 2.0, 2.83, 3.0, 4.0, 6.0, 8.0, 12.0)):
    """Controlling depth and narrowest width of the sea route from each point to open water.
    A channel cell is a sea cell at least `t` m deep whose nearest shallower-or-land cell is >= 2 cells away (about 300 m
    across at 128 m). The route is connected if such a channel (within link_m of the point) joins the open zone: water
    at least open_km from any land. Returns ctrl_depth (m, 0 if none even at 3 m), narrow_m (width in metres at depth
    >= 10 m, 0 if none) and the cell distance to 8 m water."""
    dist = ndi.distance_transform_edt(water)
    zone = ndi.binary_dilation(dist * dx / 1000.0 >= open_km, iterations=4)
    st = np.ones((3, 3), bool)
    rad = int(round(link_m / dx))

    def connected(mask):
        lab, n = ndi.label(mask, structure=st)
        ok = np.zeros(n + 1, bool)
        ok[np.unique(lab[zone & (lab > 0)])] = True
        ok[0] = False
        big = ndi.maximum_filter(ok[lab].astype(np.uint8), size=2 * rad + 1)
        return big[rows, cols] > 0

    ctrl = np.zeros(len(rows))
    for t in depths:
        m = water & (h <= -t)
        ok = connected(ndi.distance_transform_edt(m) >= 2.0)
        ctrl[ok] = t
    e10 = ndi.distance_transform_edt(water & (h <= -10))
    narrow = np.zeros(len(rows))
    for e in widths:
        ok = connected(e10 >= e)
        narrow[ok] = (2 * e - 1) * dx
    d8 = ndi.distance_transform_edt(~(water & (h <= -8))) * dx
    return ctrl, narrow, d8[rows, cols]


# ---------------------------------------------------------------------------------------------------- loading
class Grid:
    """The run reduced to 128 m, with the fields the study needs."""

    def __init__(self, path):
        d = np.load(path, allow_pickle=True)
        self.dx = 2 * float(d["dx"])
        self.x0 = float(d["x0"])
        self.z0 = float(d["z0"])
        h64, oc64 = d["h"], d["ocean"].astype(bool)
        ny, nx = h64.shape
        self.ny, self.nx = ny // 2, nx // 2

        def b(a):
            return a.reshape(self.ny, 2, self.nx, 2)

        self.water = b(oc64).sum((1, 3)) >= 2
        self.h = b(h64).mean((1, 3)).astype(np.float32)
        self.hmin = np.where(b(oc64), np.inf, b(h64)).min((1, 3)).astype(np.float32)   # lowest land cell of the four: valley floors for passes
        hs = ndi.gaussian_filter(h64, 1.0)
        gy, gx = np.gradient(hs, float(d["dx"]))
        slope = np.hypot(gx, gy)
        flat = (~oc64) & (slope < 0.05) & (h64 >= 2) & (h64 <= 80)
        self.flat = b(flat).mean((1, 3)).astype(np.float32)          # fraction of the cell that is buildable
        from studies.planet import river_ladder as RL          # river mouths with a basin of 5 km2 or more, flow in m3/s
        m = RL.mouths(path)
        self.q = np.zeros((self.ny, self.nx), np.float32)
        mc = ((m["x"] * 1000 - self.x0) / self.dx).astype(int)
        mr = ((m["y"] * 1000 - self.z0) / self.dx).astype(int)
        np.maximum.at(self.q, (np.clip(mr, 0, self.ny - 1), np.clip(mc, 0, self.nx - 1)), m["flow"].astype(np.float32))
        land4 = ~b(oc64)
        n4 = np.maximum(land4.sum((1, 3)), 1)
        self.temp = (b(d["temp"]) * land4).sum((1, 3)) / n4
        self.rain = (b(d["rain"]) * land4).sum((1, 3)) / n4
        self.lat = d["lat"][::2, ::2].astype(np.float32)
        self.lid = d["land_id"][::2, ::2]
        self.lands = [str(s) for s in d["lands"]]

    def xy(self, rows, cols):
        return (self.x0 + (2 * np.asarray(cols) + 1) * self.dx / 2) / 1000.0, (self.z0 + (2 * np.asarray(rows) + 1) * self.dx / 2) / 1000.0

    def rc(self, x, y):
        return int((y * 1000 - self.z0) / self.dx), int((x * 1000 - self.x0) / self.dx)


def disc(r_cells):
    y, x = np.mgrid[-r_cells:r_cells + 1, -r_cells:r_cells + 1]
    return (np.hypot(x, y) <= r_cells).astype(np.float32)


def window(a, r, c, k):
    return a[max(0, r - k):r + k + 1, max(0, c - k):c + k + 1]


def disc_window(a, r, c, k, fill=np.nan):
    """a within k cells of (r, c) in a disc; cells outside the disc or the grid are dropped."""
    r0, c0 = max(0, r - k), max(0, c - k)
    w = a[r0:r + k + 1, c0:c + k + 1]
    yy, xx = np.mgrid[r0:r0 + w.shape[0], c0:c0 + w.shape[1]]
    return w[np.hypot(yy - r, xx - c) <= k]


def sail_costs(water, starts, dx):
    from skimage.graph import MCP_Geometric
    cost = np.where(water, 1.0, np.inf)
    m = MCP_Geometric(cost, fully_connected=True)
    c, _ = m.find_costs([tuple(s) for s in starts])
    return np.where(np.isfinite(c), c * dx / 1000.0, np.inf)


# ---------------------------------------------------------------------------------------------------- the study
def run(path, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    g = Grid(path)
    water, h, dx = g.water, g.h, g.dx
    ny, nx = water.shape
    land = ~water
    st4 = ndi.generate_binary_structure(2, 1)
    dkm = ndi.distance_transform_edt(water) * dx / 1000.0           # km to nearest land, for sea cells

    # candidate sites: shore sea cells beside land comps of 2 km2 or more, one per 6 x 6 block
    lab_land, nl = ndi.label(land, structure=np.ones((3, 3)))
    area_l = np.bincount(lab_land.ravel(), minlength=nl + 1) * (dx / 1000.0) ** 2
    keyc = lab_land[land & (g.lid < len(g.lands))].astype(np.int64) * 16 + g.lid[land & (g.lid < len(g.lands))]
    cnt_l = np.bincount(keyc, minlength=(nl + 1) * 16).reshape(nl + 1, 16)
    comp_land = np.where(cnt_l.sum(1) > 0, cnt_l.argmax(1), 255)       # each land piece takes its majority land id
    big = area_l >= 2.0
    big[0] = False
    shore = water & ndi.binary_dilation(big[lab_land] & land, structure=st4)
    rs, cs = np.nonzero(shore)
    print(f"shore cells {len(rs)}", flush=True)
    blk = (rs // 6) * 100000 + cs // 6
    first = np.unique(blk, return_index=True)[1]
    site_r, site_c = rs[first], cs[first]
    nv_r, nv_c = g.rc(*NV_XY)
    k = np.argmin((rs - nv_r) ** 2 + (cs - nv_c) ** 2)                # shore cell nearest New Vanton's point
    nv_pt = (rs[k], cs[k])

    # ray points: every shore cell, plus a 256 m lattice of sea within 5 km of land
    lat_mask = water & (dkm <= 5.0)
    lat_mask[1::2, :] = False
    lat_mask[:, 1::2] = False
    lr, lc = np.nonzero(lat_mask)
    pts_r = np.concatenate([rs, lr])
    pts_c = np.concatenate([cs, lc])
    ptidx = -np.ones((ny, nx), np.int32)
    ptidx[pts_r, pts_c] = np.arange(len(pts_r))                        # later entries (lattice) win ties: same values
    print(f"ray points {len(pts_r)}", flush=True)
    raw = ray_fetch(water, pts_r, pts_c, dx)
    opn = raw >= OPEN_FETCH - 1
    hs_h = hs_fetch(effective_fetch(raw, opn))                         # (n, NH) gale wave height by heading
    hs_worst = hs_h.max(1)

    # wave height on the lattice grid (ny/2 x nx/2): NaN land, 99 sea out of band
    LH = np.full((ny // 2, nx // 2), np.nan, np.float32)
    LH[water[::2, ::2]] = 99.0
    LH[lr // 2, lc // 2] = hs_worst[len(rs):]
    wet = ~np.isnan(LH)
    shel = wet & (LH <= SHELTER_HS)
    comp, ncomp = ndi.label(shel, structure=np.ones((3, 3)))
    exposed = wet & ~shel
    edge = shel & ndi.binary_dilation(exposed, structure=np.ones((3, 3)))
    depthL = -h[::2, ::2]
    exp_r, exp_c = np.nonzero(exposed & (LH < 99))
    exp_tree = cKDTree(np.c_[exp_r, exp_c])
    sh_r, sh_c = np.nonzero(shel)
    sh_tree = cKDTree(np.c_[sh_r, sh_c])
    cell_km_L = 2 * dx / 1000.0

    # fields over the 128 m grid, by disc sums on the buildable fraction
    af = g.flat * (dx / 1000.0) ** 2
    flat_sum = {r: fftconvolve(af, disc(int(r * 1000 / dx)), mode="same") for r in (3, 8, 15)}
    deep_near = ndi.distance_transform_edt(~(water & (h <= -8))) * dx <= 500.0
    flat_near = ndi.binary_dilation(g.flat > 0.3, iterations=4) & True
    sheltered_shore = np.zeros((ny, nx), bool)
    sheltered_shore[rs, cs] = hs_worst[:len(rs)] <= 1.5
    usable = shore & deep_near & flat_near & sheltered_shore
    wf = fftconvolve(usable.astype(np.float32), disc(int(5000 / dx)), mode="same") * dx / 1000.0

    # sites
    allr = np.concatenate([site_r, [nv_pt[0]]])
    allc = np.concatenate([site_c, [nv_pt[1]]])
    sx, sy = g.xy(allr, allc)
    N = len(allr)
    sidx = ptidx[allr, allc]
    lat = g.lat[allr, allc]
    wbear = wind_from(lat)
    hs_s = hs_h[sidx]
    S = dict(x=sx, y=sy, lat=lat, wind_from=wbear)
    S["hs_prev"] = hs_at(hs_s, wbear)
    S["hs_worst"] = hs_s.max(1)
    S["worst_dir"] = HEAD[hs_s.argmax(1)]
    S["fetch_prev_km"] = hs_at(np.where(opn[sidx], OPEN_FETCH_USED, raw[sidx]) / 1000.0, wbear)
    S["arc_open"] = (opn[sidx].sum(1)) * 360.0 / NH

    print("approach channels", flush=True)
    S["ctrl_depth"], S["narrow_m"], S["d8_m"] = approach(h, water, allr, allc, dx)

    # sheltered body, anchorage, exits, lee shore
    anc = np.zeros(N)
    ngate = np.zeros(N, int)
    nfree = np.zeros(N, int)
    gsep = np.zeros(N)
    gates_txt = [""] * N
    lee_prev = np.full(N, np.nan)
    lee_share = np.full(N, np.nan)
    kk = int(6.0 / cell_km_L)
    kg = int(GATE_KM / cell_km_L)
    for i in range(N):
        lr0, lc0 = allr[i] / 2.0, allc[i] / 2.0
        d, j = sh_tree.query([lr0, lc0])
        label = 0
        if d * cell_km_L <= 1.0:
            label = comp[sh_r[j], sh_c[j]]
        ri, ci = int(round(lr0)), int(round(lc0))
        if label:
            r0, c0 = max(0, ri - kg), max(0, ci - kg)
            r1, c1 = ri + kg + 1, ci + kg + 1
            w = comp[r0:r1, c0:c1] == label
            yy, xx = np.mgrid[r0:r0 + w.shape[0], c0:c0 + w.shape[1]]
            rr = np.hypot(yy - lr0, xx - lc0)
            dw = depthL[r0:r1, c0:c1]
            wa = w & (rr * cell_km_L <= 6.0) & (dw >= 8) & (dw <= 40)
            anc[i] = wa.sum() * cell_km_L ** 2
            bnd = w & edge[r0:r1, c0:c1] & (rr * cell_km_L <= GATE_KM)
            cl, nc = ndi.label(ndi.binary_dilation(bnd, iterations=2), structure=np.ones((3, 3)))
            bears = []
            for q in range(1, nc + 1):
                m = (cl == q) & bnd
                if m.sum() < 2:
                    continue
                gy, gx = yy[m].mean(), xx[m].mean()
                bears.append(np.degrees(np.arctan2(gx - lc0, -(gy - lr0))) % 360.0)
            bears = np.array(bears)
            ngate[i] = len(bears)
            if len(bears):
                nfree[i] = int((angdiff(bears, wbear[i]) >= 67.5).sum())
                gsep[i] = max(angdiff(a, b) for a in bears for b in bears)
                gates_txt[i] = " ".join(f"{b:.0f}" for b in sorted(bears))
        # lee shore: from the nearest exposed lattice cell, how far downwind to land
        dd, jj = exp_tree.query([lr0, lc0])
        pr, pc = exp_r[jj] * 2, exp_c[jj] * 2
        pi = ptidx[min(pr, ny - 1), min(pc, nx - 1)]
        if pi >= 0:
            down = np.where(opn[pi], OPEN_FETCH, raw[pi]) / 1000.0
            lee_share[i] = float((down < 20.0).mean())
            lee_prev[i] = float(hs_at(down[None, :], np.array([wbear[i] + 180.0]))[0])
    S["anchor_km2"], S["n_gates"], S["n_free_gates"], S["gate_sep"], S["gate_bearings"] = anc, ngate, nfree, gsep, gates_txt
    S["lee_prev_km"], S["lee_share"] = lee_prev, lee_share
    S["_dbg"] = dict(LH=LH, comp=comp, edge=edge)

    # ground
    for r in (3, 8, 15):
        S[f"flat{r}_km2"] = flat_sum[r][allr, allc]
    S["waterfront_km"] = wf[allr, allc]

    # fresh water, climate: land within 5 km
    k5 = int(5000 / dx)
    lowland = land & (h < 150)
    qm, dq, tm, rn = np.zeros(N), np.zeros(N), np.zeros(N), np.zeros(N)
    for i in range(N):
        r, c = allr[i], allc[i]
        qs = disc_window(g.q * land, r, c, k5)
        qm[i] = qs.max() if len(qs) else 0
        lm = disc_window(lowland, r, c, k5)
        tm[i] = disc_window(g.temp, r, c, k5)[lm].mean() if lm.any() else np.nan
        rn[i] = disc_window(g.rain, r, c, k5)[lm].mean() if lm.any() else np.nan
    S["river_m3s"], S["temp_c"], S["rain_m"] = qm, tm, rn

    anchor = np.zeros((N, 2), int)
    for i in range(N):
        r, c = allr[i], allc[i]
        r0, c0 = max(0, r - 4), max(0, c - 4)
        w = np.where(land[r0:r + 5, c0:c + 5], g.hmin[r0:r + 5, c0:c + 5], np.inf)
        a = np.unravel_index(np.argmin(w), w.shape)
        anchor[i] = (r0 + a[0], c0 + a[1])
    S['land_id'] = comp_land[lab_land[anchor[:, 0], anchor[:, 1]]]

    # sailing distances
    print("sailing distances", flush=True)
    key = _key_points(g, dkm)
    S["_key"] = key
    sail = {}
    for name, pts in key["sources"].items():
        sail[name] = sail_costs(water, pts, dx)
    for name, f in sail.items():
        S["sail_" + name] = f[allr, allc]
    S["sail_other_mean"] = np.zeros(N)
    cnt = np.zeros(N)
    for ln in MAIN_LANDS:
        own = np.array([g.lands[v] == ln if v < len(g.lands) else False for v in S["land_id"]])
        d = S["sail_" + ln]
        S["sail_other_mean"] += np.where(own, 0, d)
        cnt += ~own
    S["sail_other_mean"] /= np.maximum(cnt, 1)

    hl = np.where(land, g.hmin, np.inf)                                 # land heights for the passes: lowest 64 m cell of each
    # hinterland: land reachable under 100 m, and the lowest pass to the other side
    cell_km2 = (dx / 1000.0) ** 2
    low, nlow = ndi.label(land & (hl <= 100), structure=np.ones((3, 3)))
    la = np.bincount(low.ravel(), weights=np.ones(low.size), minlength=nlow + 1) * cell_km2
    lf = np.bincount(low.ravel(), weights=af.ravel() / cell_km2, minlength=nlow + 1) * cell_km2
    al = low[anchor[:, 0], anchor[:, 1]]
    S["lowland_km2"] = np.where(al > 0, la[al], 0.0)
    S["lowland_flat_km2"] = np.where(al > 0, lf[al], 0.0)
    inner_sea_water = water & (sail["mid"] < 0.5 * sail["west_ocean"])
    in_shore = land & ndi.binary_dilation(inner_sea_water, structure=st4)
    out_shore = land & ndi.binary_dilation(water & ~inner_sea_water, structure=st4)
    pass_in = np.full(N, 9999.0)
    pass_out = np.full(N, 9999.0)
    pass_near = np.full(N, 9999.0)
    inner_site = inner_sea_water[allr, allc]
    tin = np.argwhere(in_shore)
    tout = np.argwhere(out_shore)
    _, ji = cKDTree(tin).query(anchor)                                   # nearest shore of the other side, straight line
    _, jo = cKDTree(tout).query(anchor)
    target = np.where(inner_site[:, None], tout[jo], tin[ji])
    for t in (10, 20, 30, 40, 60, 80, 100, 125, 150, 175, 200, 250, 300, 350, 400, 500, 600, 800, 1000, 1500):
        lt, _ = ndi.label(land & (hl <= t), structure=np.ones((3, 3)))
        a = lt[anchor[:, 0], anchor[:, 1]]
        li = np.unique(lt[in_shore & (lt > 0)])
        lo = np.unique(lt[out_shore & (lt > 0)])
        pass_in = np.where((pass_in == 9999) & (a > 0) & np.isin(a, li), t, pass_in)
        pass_out = np.where((pass_out == 9999) & (a > 0) & np.isin(a, lo), t, pass_out)
        pass_near = np.where((pass_near == 9999) & (a > 0) & (a == lt[target[:, 0], target[:, 1]]), t, pass_near)
    S["pass_inner_m"], S["pass_outer_m"] = pass_in, pass_out
    S["inner_side"] = inner_sea_water[allr, allc].astype(int)
    S["pass_other_m"] = np.where(S["inner_side"] == 1, pass_out, pass_in)
    S["pass_near_m"] = pass_near
    S["near_other_km"] = np.hypot(*(np.array([allr, allc]).T - target).T) * dx / 1000.0


    score(S)
    save_csv(S, os.path.join(out_dir, "sites.csv"))
    S["_nv_index"] = N - 1
    return g, S


def _key_points(g, dkm):
    """The fault strait (narrowest neck of water between North and West), the middle of the inner sea, the shores of each
    main land, and the open western ocean. Each as a list of start cells for the sailing distances."""
    water = g.water
    ny, nx = water.shape
    edt = ndi.distance_transform_edt(water)
    x0, x1, y0, y1 = -85.0, -55.0, -55.0, -40.0
    r_a, c_a = g.rc(x0, y0)
    r_b, c_b = g.rc(x1, y1)
    best = None
    for c in range(c_a, c_b):
        col = edt[r_a:r_b, c]
        m = col.max()
        if best is None or m < best[0]:
            best = (m, r_a + int(col.argmax()), c)
    strait = (best[1], best[2])
    r_a, c_a = g.rc(-48.0, -48.0)
    r_b, c_b = g.rc(-5.0, 45.0)
    sub = edt[r_a:r_b, c_a:c_b]
    j = np.unravel_index(np.argmax(sub), sub.shape)
    mid = (r_a + j[0], c_a + j[1])
    st4 = ndi.generate_binary_structure(2, 1)
    src = {"strait": [strait], "mid": [mid]}
    for ln in MAIN_LANDS:
        i = g.lands.index(ln)
        lm = (g.lid == i) & ~water
        sh = water & ndi.binary_dilation(lm, structure=st4)
        src[ln] = list(zip(*np.nonzero(sh)))
    xs = (g.x0 + (2 * np.arange(nx) + 1) * g.dx / 2) / 1000.0
    ocean = (edt * g.dx / 1000.0 >= 15.0) & (xs < -95.0)[None, :]
    src["west_ocean"] = list(zip(*np.nonzero(ocean)))
    return dict(sources=src, strait=strait, mid=mid)


# ---------------------------------------------------------------------------------------------------- scores
def score(S):
    """Add 0-1 scores for each group and the weighted total. See the README for the formulas."""
    def s_hs(hs):                                    # 0.5 m or less = 1, 4 m or more = 0, straight on a log scale
        return clip01(1 - np.log(np.maximum(hs, 0.5) / 0.5) / np.log(8.0))
    S["sc_shelter"] = 0.6 * s_hs(S["hs_worst"]) + 0.4 * s_hs(S["hs_prev"])
    appr = 0.5 * clip01(S["ctrl_depth"] / 12.0) + 0.5 * clip01(S["narrow_m"] / 700.0)
    S["sc_depth"] = 0.3 * clip01(1 - S["d8_m"] / 1000.0) + 0.7 * appr
    S["sc_anchorage"] = clip01(np.log10(np.maximum(S["anchor_km2"], 0.1) / 0.1) / np.log10(50.0))
    ng, nf = S["n_gates"], S["n_free_gates"]
    free = np.where(ng == 0, 0.5, np.where(nf >= 2, 1.0, np.where(nf == 1, 0.6, 0.2)))
    lee = 0.5 * clip01(np.nan_to_num(S["lee_prev_km"], nan=0.0) / 40.0) + 0.5 * (1 - np.nan_to_num(S["lee_share"], nan=1.0))
    S["sc_access"] = 0.5 * free + 0.5 * lee
    S["sc_ground"] = 0.25 * clip01(S["flat3_km2"] / 12.0) + 0.25 * clip01(S["flat8_km2"] / 60.0) + \
        0.2 * clip01(S["flat15_km2"] / 200.0) + 0.3 * clip01(S["waterfront_km"] / 12.0)
    S["sc_water"] = clip01(np.log10(np.maximum(S["river_m3s"], 0.3) / 0.3) / np.log10(100.0))
    p = S["pass_other_m"]
    S["sc_hinterland"] = 0.35 * clip01(np.log10(np.maximum(S["lowland_km2"], 10) / 10) / np.log10(200.0)) + \
        0.35 * clip01(np.log10(np.maximum(S["lowland_flat_km2"], 5) / 5) / np.log10(80.0)) + \
        0.3 * clip01(1 - p / 400.0)
    ex = lambda d, k: np.exp(-np.where(np.isfinite(d), d, 1e4) / k)
    S["sc_position"] = 0.4 * ex(S["sail_strait"], 60.0) + 0.3 * ex(S["sail_other_mean"], 150.0) + \
        0.15 * ex(S["sail_mid"], 100.0) + 0.15 * ex(S["sail_west_ocean"], 80.0)
    t = np.nan_to_num(S["temp_c"], nan=-5.0)
    r = np.nan_to_num(S["rain_m"], nan=0.0)
    wet = np.minimum(clip01((r - 0.2) / 0.4), clip01((3.5 - r) / 1.3))
    S["sc_climate"] = 0.7 * clip01((t - 2.0) / 7.0) + 0.3 * wet
    S["score"] = sum(w * S["sc_" + k] for k, w in WEIGHTS.items())


def save_csv(S, path):
    cols = [k for k, v in S.items() if not k.startswith("_") and hasattr(v, "__len__") and len(v) == len(S["x"])]
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for i in range(len(S["x"])):
            w.writerow([f"{S[k][i]:.4g}" if isinstance(S[k][i], (float, np.floating)) else S[k][i] for k in cols])


def load_csv(path):
    with open(path) as f:
        rd = csv.DictReader(f)
        rows = list(rd)
    S = {}
    for k in rows[0]:
        try:
            S[k] = np.array([float(r[k]) for r in rows])
        except ValueError:
            S[k] = np.array([r[k] for r in rows])
    return S


# ---------------------------------------------------------------------------------------------------- reporting
GROUPS = list(WEIGHTS)



WEIGHT_SETS = {
    "default": WEIGHTS,
    "equal": {k: 1 / 9 for k in WEIGHTS},
    "harbour-physics (shelter, depth, anchorage, access heavy)": dict(shelter=0.25, depth=0.2, anchorage=0.15, access=0.15, ground=0.07,
                                                                    water=0.03, hinterland=0.05, position=0.05, climate=0.05),
    "city-growth (ground, hinterland, water heavy)": dict(shelter=0.1, depth=0.1, anchorage=0.05, access=0.05, ground=0.25, water=0.12,
                                                         hinterland=0.2, position=0.08, climate=0.05),
    "trade-position (position heavy)": dict(shelter=0.12, depth=0.12, anchorage=0.06, access=0.06, ground=0.12, water=0.04,
                                           hinterland=0.12, position=0.3, climate=0.06),
}


def sensitivity(S, nvi, same, lines):
    xy = np.c_[S["x"], S["y"]]
    lines.append("Rank of New Vanton under other weightings (distinct harbours 10 km apart, New Vanton's own 10 km left out):")
    for name, w in WEIGHT_SETS.items():
        v = sum(wi * S["sc_" + k] for k, wi in w.items())
        pk = nms(xy, v, 10.0, order_mask=~same)
        r = 1 + int((v[pk] > v[nvi]).sum())
        lines.append(f"  {name:<58} New Vanton {v[nvi]:.3f} rank {r}; best elsewhere ({S['x'][pk[0]]:.1f}, {S['y'][pk[0]]:.1f}) {v[pk[0]]:.3f}")


def rank_report(S, out_dir):
    xy = np.c_[S["x"], S["y"]]
    nv = S["_nv_index"]
    # New Vanton = the best-scoring site within NV_PEN km of its point
    near = np.hypot(S["x"] - NV_XY[0], S["y"] - NV_XY[1]) <= NV_PEN
    nvi = np.flatnonzero(near)[np.argmax(S["score"][near])]
    same = np.hypot(S["x"] - S["x"][nvi], S["y"] - S["y"][nvi]) < 10.0
    lines = []
    P = lines.append
    cand = ~same
    top_all = nms(xy, S["score"], 10.0)
    top_far = nms(xy, S["score"], 10.0, order_mask=cand)
    R_top = top_far
    rank_nv = 1 + int((S["score"][top_far] > S["score"][nvi]).sum())
    P(f"New Vanton: site {nvi} at x {S['x'][nvi]:.1f} y {S['y'][nvi]:.1f}; score {S['score'][nvi]:.3f}; rank {rank_nv} among distinct "
      f"harbours (picks 10 km apart, New Vanton's own 10 km left out). Sites scored: {len(S['x'])}.")
    P("")
    P("Best 25 on the whole map (picks 10 km apart):")
    hdr = f"{'#':>2} {'x':>7} {'y':>7} {'score':>5}  " + " ".join(f"{k[:5]:>5}" for k in GROUPS) + "  land"
    P(hdr)
    land_names = ["north", "west", "vincentia", "east", "southwest", "arc", "kostati", "south", "outer_ring", "middle_isles"]
    for n, i in enumerate(top_all[:25], 1):
        ln = land_names[int(S["land_id"][i])] if int(S["land_id"][i]) < len(land_names) else "?"
        P(f"{n:>2} {S['x'][i]:7.1f} {S['y'][i]:7.1f} {S['score'][i]:5.3f}  " + " ".join(f"{S['sc_' + k][i]:5.2f}" for k in GROUPS) + f"  {ln}")
    P("")
    near_strait = S["sail_strait"] <= 40.0
    top_str = nms(xy, S["score"], 6.0, order_mask=near_strait)
    P("Best 10 within 40 km sailing of the fault strait (picks 6 km apart):")
    P(hdr + "  sail_strait_km")
    for n, i in enumerate(top_str[:10], 1):
        P(f"{n:>2} {S['x'][i]:7.1f} {S['y'][i]:7.1f} {S['score'][i]:5.3f}  " + " ".join(f"{S['sc_' + k][i]:5.2f}" for k in GROUPS) + f"  {S['sail_strait'][i]:5.1f}")
    ns = [i for i in top_str if not same[i]]
    rank_str = 1 + int((S["score"][[i for i in top_str if not same[i]]] > S["score"][nvi]).sum())
    P(f"New Vanton's rank among sites within 40 km sailing of the strait (own 10 km left out): {rank_str}")
    P("  raw values of those ten: x, y, flat3 km2, flat8 km2, river m3/s, anchorage km2, free exits/exits, steepest-case wave m")
    for n, i in enumerate(top_str[:10], 1):
        P(f"  {n:>2} {S['x'][i]:7.1f} {S['y'][i]:7.1f}  {S['flat3_km2'][i]:5.1f} {S['flat8_km2'][i]:6.1f} {S['river_m3s'][i]:7.1f} "
          f"{S['anchor_km2'][i]:6.1f}  {int(S['n_free_gates'][i])}/{int(S['n_gates'][i])}  {S['hs_worst'][i]:.2f}")
    P("")
    P("Best site on each main land (picks as above):")
    names = ["north", "west", "vincentia", "east", "southwest", "arc", "kostati", "south", "outer_ring", "middle_isles"]
    for li in (0, 1, 3, 4, 7):
        mk = S["land_id"] == li
        j = int(np.argmax(np.where(mk, S["score"], -1)))
        P(f"  {names[li]:<10} ({S['x'][j]:.1f}, {S['y'][j]:.1f}) score {S['score'][j]:.3f}  flat3 {S['flat3_km2'][j]:.1f} km2, river {S['river_m3s'][j]:.0f} m3/s, "
          f"lowland {S['lowland_km2'][j]:.0f} km2")
    P("")
    P("New Vanton on each measure (score 0-1 and rank among distinct harbours, picks 10 km apart, on that measure alone):")
    nv_rank = {}
    for k in GROUPS + ["total"]:
        v = S["score"] if k == "total" else S["sc_" + k]
        pk = nms(xy, v, 10.0, order_mask=cand)
        r = 1 + int((v[pk] > v[nvi]).sum())
        nv_rank[k] = r
        P(f"  {k:<11} {v[nvi]:.2f}   rank {r}")
    P("")
    P("Rivals that beat New Vanton on a measure (best 4 distinct harbours each; x, y world km):")
    rivals = {}
    for k in GROUPS:
        v = S["sc_" + k]
        pk = nms(xy, v, 10.0, order_mask=cand)
        pk = [i for i in pk if v[i] > v[nvi] + 1e-9][:4]
        rivals[k] = pk
        P(f"  {k}: " + "; ".join(f"({S['x'][i]:.1f}, {S['y'][i]:.1f}) {v[i]:.2f}" for i in pk) if pk else f"  {k}: none")
    P("")
    sensitivity(S, nvi, same, lines)
    P("")
    P("Raw values, New Vanton and the best rivals (first column New Vanton):")
    cols = [nvi] + [int(i) for i in R_top[:6]]
    keys = ("x", "y", "hs_prev", "hs_worst", "arc_open", "ctrl_depth", "narrow_m", "d8_m", "anchor_km2", "n_gates", "n_free_gates", "gate_bearings",
            "lee_prev_km", "lee_share", "flat3_km2", "flat8_km2", "flat15_km2", "waterfront_km", "river_m3s", "lowland_km2",
            "lowland_flat_km2", "pass_near_m", "near_other_km", "pass_other_m", "sail_strait", "sail_mid", "sail_other_mean", "sail_west_ocean", "temp_c", "rain_m")
    P(f"{'':<18}" + " ".join(f"{'NV' if j == 0 else 'R' + str(j):>9}" for j in range(len(cols))))
    for k in keys:
        vals = []
        for i in cols:
            v = S[k][i]
            vals.append(f"{v:>9}" if isinstance(v, (str, np.str_)) else f"{float(v):9.2f}")
        P(f"{k:<18}" + " ".join(vals))
    P("")
    P("New Vanton raw values:")
    for k in ("hs_prev", "hs_worst", "fetch_prev_km", "arc_open", "ctrl_depth", "narrow_m", "d8_m", "anchor_km2", "n_gates", "n_free_gates",
              "gate_bearings", "wind_from", "lee_prev_km", "lee_share", "flat3_km2", "flat8_km2", "flat15_km2", "waterfront_km",
              "river_m3s", "lowland_km2", "lowland_flat_km2", "pass_inner_m", "pass_outer_m", "sail_strait", "sail_mid",
              "sail_other_mean", "sail_west_ocean", "temp_c", "rain_m"):
        P(f"  {k:<18} {S[k][nvi]}")
    with open(os.path.join(out_dir, "ranks.txt"), "w") as f:
        f.write("\n".join(lines))
    print("\n".join(lines))
    return dict(nvi=nvi, same=same, top_all=top_all, top_str=top_str, top_far=top_far, rivals=rivals, nv_rank=nv_rank)


def main(argv):
    if not argv:
        sys.exit(__doc__)
    out_dir = argv[1] if len(argv) > 1 else "out/harbours"
    g, S = run(argv[0], out_dir)
    R = rank_report(S, out_dir)
    from studies.planet import harbours_pics
    harbours_pics.make(g, S, R, out_dir)


if __name__ == "__main__":
    main(sys.argv[1:])
