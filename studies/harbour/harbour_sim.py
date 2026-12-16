"""New Vanton harbour: a landscape-history simulation at 20 m per cell.

Stages, in the order nature applied them:
  1. Rivers cut valleys into tilted bedrock while the sea stood low (stream-power incision, C kernel).
  2. A glacier from the mountains to the east deepens the valleys, leaves drumlins, and builds an
     end moraine and an outwash plain where it stopped.
  3. Meltwater ponds behind the moraine, spills at its lowest point and cuts the gap.
  4. The sea rises to today's level and drowns the valleys.
  5. Waves from the north-west carry sand south and build a spit across the outer bay.
The old-town peninsula is then set in at the tip of the bedrock ridge between the two rivers.

Run: python3 harbour_sim.py   ->  stages.npz, harbour_sim_metrics.json
"""
import ctypes
import json
import numpy as np
from scipy import ndimage as ndi
from scipy.interpolate import splprep, splev
from PIL import Image, ImageDraw
from skimage.morphology import reconstruction

DX = 20.0
NX, NY = 1125, 1150                      # 22.5 km east-west, 23 km north-south
X_OFF = 3.5                              # km of sea floor west of the pre-ice coast
SEED = 5
rng = np.random.default_rng(SEED)
yy, xx = np.mgrid[0:NY, 0:NX]
Xk = xx * DX / 1000 - X_OFF              # km east of the pre-ice coast
Yk = yy * DX / 1000                      # km south of the north edge
WALL = (7.8, 12.0)                       # km: where the old town's wall will stand

lib = ctypes.CDLL("./liberode.so")
lib.erode.argtypes = [np.ctypeslib.ndpointer(np.float64), np.ctypeslib.ndpointer(np.float32), np.ctypeslib.ndpointer(np.float64),
                      np.ctypeslib.ndpointer(np.float64), ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
                      ctypes.c_double, ctypes.c_double, np.ctypeslib.ndpointer(np.int32), np.ctypeslib.ndpointer(np.float64),
                      ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double]


def px(xk, yk):
    return int(round((xk + X_OFF) * 1000 / DX)), int(round(yk * 1000 / DX))


INFLOW = []                              # river entries at the domain edge, set in stage 1


def incise(h, K, steps, total, base, a_crit=5e4):
    """Run the river-incision kernel. `total` is erodibility x time; returns bed, drainage area, water surface."""
    h = np.ascontiguousarray(h, np.float64); K = np.ascontiguousarray(K, np.float32)
    area = np.zeros_like(h); surf = np.zeros_like(h)
    idx = np.array([y * NX + x for x, y, _ in INFLOW], np.int32); a_in = np.array([a for *_, a in INFLOW], np.float64)
    lib.erode(h, K, area, surf, NX, NY, steps, total / max(steps, 1), 0.5, base, DX, idx, a_in, len(idx), 0.03 if total > 0 else 0.0, 1e-5, a_crit)
    return h, area, surf


def noise(sig, anis=None):
    f = ndi.gaussian_filter(rng.standard_normal((NY, NX)), anis if anis else sig)
    return f / np.abs(f).max()


def dist_to_line(pts_km):
    """Distance in km from every cell to a polyline given in km."""
    m = np.ones((NY, NX), bool)
    for (xa, ya), (xb, yb) in zip(pts_km[:-1], pts_km[1:]):
        (x0, y0), (x1, y1) = px(xa, ya), px(xb, yb)
        n = int(max(abs(x1 - x0), abs(y1 - y0))) + 1
        xs = np.clip(np.linspace(x0, x1, n).round().astype(int), 0, NX - 1); ys = np.clip(np.linspace(y0, y1, n).round().astype(int), 0, NY - 1)
        m[ys, xs] = False
    return ndi.distance_transform_edt(m) * DX / 1000


def curve(pts):
    """A smooth curve through control points, as a dense polyline in km."""
    p = np.array(pts, float); tck, _ = splprep([p[:, 0], p[:, 1]], s=0, k=min(3, len(p) - 1))
    return list(zip(*splev(np.linspace(0, 1, 60 * len(p)), tck)))


def widen(h, area, a_min, width_c, side, material=None, wfac=None):
    """Give rivers a valley floor: width grows with drainage area, sides rise at a slope set by the ground."""
    chan = area > a_min
    d, (iy, ix) = ndi.distance_transform_edt(~chan, return_indices=True)
    zc = ndi.gaussian_filter(h[iy, ix], 4); wf = width_c * np.sqrt(area[iy, ix])
    if material is not None:
        wf = wf * ndi.gaussian_filter(np.take(np.array(wfac), material), 14)
        slope = ndi.gaussian_filter(np.take(np.array(side), material), 10)
    else:
        slope = side
    wf = ndi.gaussian_filter(wf, 10) * (1 + 0.38 * WOBBLE)
    cut = np.maximum(0, h - (zc + slope * np.maximum(0, d * DX - wf / 2)))
    return h - bend(ndi.gaussian_filter(cut, 7))


def bend(field):
    """Bend a guide field with smooth displacement so structural lines wander as real ones do."""
    return ndi.map_coordinates(field, [yy + BEND_Y, xx + BEND_X], order=1, mode="nearest")


# ------------------------------------------------------------------ 1. bedrock and pre-ice rivers
fade = 1 - np.exp(-(np.hypot(Xk - (WALL[0] - 0.5), Yk - (WALL[1] + 0.15)) / 1.5) ** 2)      # structure is pinned where the old town will sit
BEND_X = (16 * noise(40) + 6 * noise(14)) * fade; BEND_Y = (18 * noise(40) + 6 * noise(14)) * fade; WOBBLE = noise(16)
# hard rock: the ridge the city stands on, and a sill (a sheet of hard rock) along the river's north bank
ridge = bend(dist_to_line(curve([(6.6, 12.05), (7.8, 12.0), (9.2, 11.9), (11.0, 11.6), (14.0, 11.1), (19.3, 10.4)])))
ridge_hw = np.interp(Xk, [6.6, 7.5, 8.3, 10.2, 17], [0.18, 0.26, 0.45, 1.0, 1.4])
sill = bend(dist_to_line(curve([(19.3, 5.5), (17.6, 6.5), (16.0, 6.6), (14.4, 7.4), (13.0, 8.3), (11.6, 8.4), (10.2, 9.0), (9.0, 9.6), (7.8, 9.6), (7.0, 9.9)])))
# weak belts the rivers follow: main river, southern strait, and two small side rivers
north_belt = bend(dist_to_line(curve([(19.3, 6.6), (17.6, 7.6), (16.0, 7.7), (14.4, 8.5), (13.0, 9.4), (11.6, 9.5), (10.2, 10.1), (9.0, 10.7), (7.8, 10.7), (6.7, 11.2), (5.7, 12.1), (4.7, 12.7), (3.2, 12.9), (1.2, 13.4), (-3.5, 13.6)])))
south_belt = bend(dist_to_line(curve([(19.3, 15.6), (17.5, 14.6), (15.8, 14.7), (14.2, 13.9), (12.8, 14.0), (11.6, 13.4), (10.4, 13.5), (9.4, 13.1), (8.4, 13.2), (7.4, 13.0), (6.4, 13.0), (5.6, 12.6)])))
ne_belt = bend(dist_to_line(curve([(15.5, 0), (14.2, 1.6), (14.4, 3.2), (12.8, 4.4), (12.2, 5.8), (10.8, 6.5), (10.0, 7.6), (8.6, 7.9), (7.6, 8.6), (6.4, 8.9), (5.8, 9.9), (5.5, 11.0), (5.3, 12.0)])))
se_belt = bend(dist_to_line(curve([(13.0, 23), (11.6, 21.4), (11.4, 19.8), (10.0, 18.8), (9.4, 17.4), (8.2, 16.6), (7.6, 15.4), (6.8, 14.6), (6.2, 13.6), (5.5, 12.9)])))


def blob(cx, cy, rx, ry, rot=0.0):
    c, s_ = np.cos(np.deg2rad(rot)), np.sin(np.deg2rad(rot))
    u = (Xk - cx) * c + (Yk - cy) * s_; v = -(Xk - cx) * s_ + (Yk - cy) * c
    return np.sqrt((u / rx) ** 2 + (v / ry) ** 2)


# a lowland of weak rock where the valleys meet, with arms behind the sill and south of the ridge
r_low = np.minimum.reduce([blob(6.3, 12.4, 2.9, 3.9), blob(8.8, 8.1, 2.4, 1.1, -15), blob(9.0, 13.5, 1.6, 0.8, 5), blob(7.0, 15.4, 0.9, 1.6, -25)])
r_low = bend(r_low) + 0.16 * noise(20) + 0.07 * noise(8)
hard = np.clip(np.exp(-(ridge / (ridge_hw * 0.8)) ** 2) + np.exp(-(sill / 0.24) ** 2), 0, 1)
low = np.clip((1 - r_low) / 0.25, 0, 1) * (1 - hard)

z = np.where(Xk >= 0, 3 + 2.2 * Xk + 0.22 * Xk ** 2, 3 + 6.0 * Xk)
z += 13 * (0.5 * noise(60) + 0.3 * noise(25) + 0.2 * noise(9)) + 7 * noise(None, (10, 45))
z += 2.0 * np.abs(Yk - 11.8) * np.clip(Xk / 3, 0, 1)            # the country rises gently away from the main valley
z = np.where(z > 0, z * (1 - 0.6 * low), z)
z += 10 * np.exp(-(ridge / ridge_hw) ** 2) + 28 * np.exp(-(sill / 0.3) ** 2)
z -= 24 * np.exp(-(north_belt / 0.42) ** 2) + 17 * np.exp(-(south_belt / 0.34) ** 2) + 8 * np.exp(-(ne_belt / 0.25) ** 2) + 8 * np.exp(-(se_belt / 0.25) ** 2)
ridge_fac = 1 - 0.8 * hard                                                # 0.2 on hard rock, 1 elsewhere
K = ridge_fac * (1 + 4 * np.exp(-(north_belt / 0.3) ** 2) + 2.5 * np.exp(-(south_belt / 0.24) ** 2) + 1.0 * low)      # the side rivers get no help: they stay steep
K *= np.exp(0.35 * noise(18))

INFLOW = [(NX - 1, int(np.argmin(north_belt[:, -1])), 9.0e8), (NX - 1, int(np.argmin(south_belt[:, -1])), 1.6e8),
          (int(np.argmin(ne_belt[0, :])), 0, 6.0e7), (int(np.argmin(se_belt[-1, :])), NY - 1, 5.0e7)]
h, area, _ = incise(z, K, 70, 1.6, -25.0)
h = widen(h, area, 3e7, 0.03, 0.30)
stage_rivers, area_pre = h.copy(), area.copy()

# ------------------------------------------------------------------ 2. the glacier
margin_x = 4.4 - 1.2 * np.exp(-((Yk - 12.5) / 4.5) ** 2) + 0.42 * ndi.gaussian_filter1d(rng.standard_normal(NY), 45)[:, None] / 0.12 + 0.14 * ndi.gaussian_filter1d(rng.standard_normal(NY), 14)[:, None] / 0.2
dm = Xk - margin_x                                           # km inside the ice (negative = beyond it)
inside = np.clip(dm / 0.8, 0, 1)
WOB2 = bend(noise(35)) + 0.5 * bend(noise(12)) + 0.5 * noise(8)     # valley walls are uneven at every scale


def trough_cut(hh, chan, W, D, rim):
    """Ice turns a river valley into a U-shaped trough: W km half-width, D m below the old river bed."""
    d, (iy, ix) = ndi.distance_transform_edt(~chan, return_indices=True); d = d * DX / 1000
    zc = ndi.gaussian_filter(hh[iy, ix], 8)
    return np.maximum(0, hh - (zc - D + (D + rim) * (d / (W * (1 + 0.28 * WOB2))) ** 2)), d


cut_main, d_main = trough_cut(h, area_pre > 4e8, 0.70, 40, 12)
cut_mid, d_mid = trough_cut(h, area_pre > 1.3e8, 0.27, 22, 6)
cut_small, _ = trough_cut(h, area_pre > 2.5e7, 0.13, 8, 3)
resist = 0.3 + 0.7 * ridge_fac                               # hard rock resists the ice
h = h - np.maximum.reduce([cut_main, cut_mid, cut_small]) * inside * resist - 4 * inside * resist
floor = -14 + 5 * noise(22) + 3 * noise(9)                    # weak rock is planed down to a little below today's sea level
h = h - low * inside * np.clip(h - floor, 0, None) * 0.92
X0 = WALL[0] - 1.05
ramp = 4 + 4 * (Xk - X0) + 3 * np.clip(Xk - X0, 0, None) ** 2            # ice rides up the ridge's seaward end, smoothing it into a ramp
on_ridge = np.exp(-(ridge / (ridge_hw * 1.2)) ** 2) * (Xk < WALL[0] + 2.6)
h = np.where((on_ridge > 0.3) & (h > ramp), ramp + (h - ramp) * (1 - on_ridge), h)
h = h + inside * (ndi.gaussian_filter(h, 4.5) - h) + 3.0 * inside * noise(8)      # ice planes off small ravines and leaves hummocky till
material = np.zeros((NY, NX), np.int8); material[dm > 0] = 1
trough = ndi.gaussian_filter(np.clip(1 - d_main / 0.85, 0, 1) + 0.6 * np.clip(1 - d_mid / 0.35, 0, 1), 8).clip(0, 1)

swarm = noise(70) + 0.35 * ndi.gaussian_filter(low, 10)
n_dr = 0
for _ in range(1500):                                        # drumlins: streamlined till hills aligned with ice flow
    cx, cy = rng.integers(50, NX - 50), rng.integers(50, NY - 50)
    if (dm[cy, cx] < 0.5 or d_main[cy, cx] < 0.6 or d_mid[cy, cx] < 0.3 or swarm[cy, cx] < 0.05 or Xk[cy, cx] > 14.5 or hard[cy, cx] > 0.3
            or np.hypot(Xk[cy, cx] - (WALL[0] - 0.5), Yk[cy, cx] - (WALL[1] + 0.15)) < 0.8):
        continue
    inb = low[cy, cx] > 0.5
    L = rng.uniform(450, 950); hd = rng.uniform(14, 30) if inb else rng.uniform(8, 22); wd = L / rng.uniform(2.4, 3.4); th = np.deg2rad(rng.normal(10, 9))
    r = int(L / DX); sl = (slice(cy - r, cy + r + 1), slice(cx - r, cx + r + 1))
    u = (xx[sl] - cx) * DX; v = (yy[sl] - cy) * DX
    a, b = u * np.cos(th) + v * np.sin(th), -u * np.sin(th) + v * np.cos(th)
    h[sl] += hd * np.exp(-((a / (L / 2.3)) ** 2 + (b / (wd / 2.3)) ** 2)); n_dr += 1

crest = (38 + 14 * ndi.gaussian_filter1d(rng.standard_normal(NY), 30)[:, None] / 0.15) * (1 - 0.5 * trough)
mor = crest * np.where(dm > 0, np.exp(-(dm / 0.25) ** 2), np.exp(-(dm / 0.40) ** 2)) * (1 + 0.25 * noise(9))
h += mor; material[mor > 4] = 2
out = 12.0 + 2.2 * dm + 1.5 * noise(30) + 0.7 * noise(8)     # outwash plain sloping seaward from the moraine's foot
fill = (dm < 0) & (out > h) & (out > -6)
material[fill & (out - h > 1)] = 3; h = np.where(fill, out, h)
stage_ice = h.copy(); ice_mask = dm > 0

# meltwater streams from the ice front cut shallow valleys across the outwash plain, graded to the low sea
gap_row = int(np.argmin([d_main[y, min(NX - 1, max(0, int((margin_x[y, 0] + X_OFF) * 1000 / DX)))] for y in range(NY)]))
rivers_in = list(INFLOW); INFLOW.clear()
for yk in np.sort(rng.uniform(1.2, NY * DX / 1000 - 1.2, 11)):
    row = int(yk * 1000 / DX)
    if abs(row - gap_row) * DX / 1000 > 2.2:
        INFLOW.append((int((margin_x[row, 0] - 0.5 + X_OFF) * 1000 / DX), row, float(rng.uniform(1.2e7, 6e7))))
Ko = (material == 3).astype(np.float32) * np.exp(0.5 * noise(10)).astype(np.float32)
h, a_melt, _ = incise(h, Ko, 30, 0.8, -22.0, a_crit=4e5)
h = widen(h, a_melt, 1.0e7, 0.022, [1.5, 1.5, 0.3, 0.04], material, [0.0, 0.0, 0.0, 1.0])
INFLOW.clear(); INFLOW.extend(rivers_in)

# ------------------------------------------------------------------ 3. the lake behind the moraine, and its escape
_, area0, lake_surface = incise(h, K, 1, 0.0, -22.0)
stage_lake = (h.copy(), lake_surface.copy())
trunk = ndi.gaussian_filter((area0 > 3e7).astype(float), 18); trunk = np.clip(trunk / trunk.max() * 3, 0, 1)   # the corridor the escaping river follows
Kp = K * (np.take(np.array([1.0, 1.5, 2.0, 0.25]), material) + np.take(np.array([0.0, 0.0, 4.0, 9.0]), material) * trunk)
h, area, _ = incise(h, Kp, 40, 0.2, -22.0, a_crit=4e5)
h = widen(h, area, 3e7, 0.046, [1.5, 1.5, 0.16, 0.035], material, [0.0, 0.0, 0.55, 1.7])   # only loose moraine and outwash give way
n_kettle = 0
for _ in range(400):                                         # kettles: pits left where buried ice blocks melted
    cx, cy = rng.integers(60, NX - 60), rng.integers(60, NY - 60)
    if not (-1.8 < dm[cy, cx] < 0.45) or area[cy, cx] > 1e6 or a_melt[cy, cx] > 1e6 or h[cy, cx] < 5:
        continue
    rr = rng.uniform(50, 140); dep = rng.uniform(4, 10); r = int(3 * rr / DX); sl = (slice(cy - r, cy + r + 1), slice(cx - r, cx + r + 1))
    h[sl] -= dep * np.exp(-(((xx[sl] - cx) * DX) ** 2 / rr ** 2 * rng.uniform(0.6, 1.6) + ((yy[sl] - cy) * DX) ** 2 / rr ** 2)); n_kettle += 1

# ------------------------------------------------------------------ 4. the sea rises; mud settles in sheltered water
sea = h <= 0
lab, _ = ndi.label(sea); ocean = lab == lab[NY // 2, 2]
coast_x = np.array([np.argmax(~sea[y]) if (~sea[y]).any() else NX - 1 for y in range(NY)])
line_x = ndi.gaussian_filter1d(ndi.median_filter(coast_x, 401, mode="nearest").astype(float), 40)   # the general line of the outer shore
stage_drowned = h.copy()

# ------------------------------------------------------------------ 5. waves and drifting sand
# sand moves south along the outer shore; across a bay mouth it builds a spit, and the bay's outflow keeps an inlet open
gap = coast_x - line_x > 30
glab, gn = ndi.label(gap)
im = Image.fromarray(np.zeros((NY, NX), np.uint8)); dr = ImageDraw.Draw(im)
spits = []
for g in range(1, gn + 1):
    rows = np.where(glab == g)[0]
    if len(rows) < 5 or rows[0] < 50 or rows[-1] > NY - 50:
        continue
    big = len(rows) >= 30
    y0, y1 = (rows[0] - 6, rows[-1] + 6) if big else (rows[0] - 3, rows[-1] + 3)
    inlet = 0 if len(rows) < 30 else int(min(52, 0.38 * len(rows)))     # small mouths close into lagoons; a big one keeps about 1 km open
    tip = y1 - inlet if inlet else y1
    t = np.linspace(0, 1, 7); ys = y0 + (tip - y0) * t
    lead = [(coast_x[y0 - 40] + 3, y0 - 40), (coast_x[y0 - 20] + 3, y0 - 20)] if big else [(coast_x[y0 - 9] + 3, y0 - 9)]                       # the spit continues the curve of the shore it grows from
    u = np.clip((ys - y0) / (y1 - y0), 0, 1)
    xs = np.interp(ys, [y0, y1], [coast_x[y0] + 3, coast_x[y1]]) - (20 if big else 0.06 * len(rows)) * np.sin(np.pi * u) ** 0.7 + (3.5 if big else 0.6) * np.sin(u * 7.0 + g)   # bowed seaward, never ruler-straight
    pts = lead + list(zip(xs, ys))
    if inlet:
        pts += [(xs[-1] + 5, tip + 9), (xs[-1] + 13, tip + 14)]          # the tip curls landward
    elif not big:
        pts += [(coast_x[y1 + 9] + 3, y1 + 9)]
    p = np.array(pts); tck, _ = splprep([p[:, 0], p[:, 1]], s=0, k=3); cx, cy = splev(np.linspace(0, 1, 500), tck)
    for i, (x, y) in enumerate(zip(cx, cy)):
        f = i / 499; w = ((8.0 - 3.2 * f) if big else 3.4) * (1 + 0.14 * np.sin(f * 21 + g) * np.cos(f * 9))
        dr.ellipse([x - w, y - w, x + w, y + w], fill=255)
    spits.append({"north_row": int(y0), "tip_row": int(tip), "south_row": int(y1), "length_km": round(float(np.hypot(np.diff(cx), np.diff(cy)).sum()) * DX / 1000, 1), "inlet_km": round(inlet * DX / 1000, 2)})
sand = ndi.gaussian_filter((np.asarray(im) > 127).astype(float), 1.5) > 0.5
h = np.where(sand, np.maximum(h, 2.5), h)
# inside the bay, waves working on the drumlins trail sand bars from island to island or island to shore
land = h > 0; lab, n = ndi.label(land); sizes = ndi.sum(land, lab, range(1, n + 1)); mainland = int(np.argmax(sizes)) + 1
im2 = Image.fromarray(np.zeros((NY, NX), np.uint8)); dr2 = ImageDraw.Draw(im2); n_bar = 0
for i in range(1, n + 1):
    if i == mainland or not 40 <= sizes[i - 1] <= 2500:
        continue
    isl = lab == i; ys_, xs_ = np.where(isl)
    if dm[int(ys_.mean()), int(xs_.mean())] < 0.4 or rng.random() > 0.6:
        continue
    d, (iy, ix) = ndi.distance_transform_edt(~(land & ~isl), return_indices=True)
    k = int(np.argmin(d[ys_, xs_])); gapm = d[ys_[k], xs_[k]] * DX
    p0 = np.array([xs_[k], ys_[k]], float); p1 = np.array([ix[ys_[k], xs_[k]], iy[ys_[k], xs_[k]]], float)
    lx = np.linspace(p0[0], p1[0], 24).round().astype(int); ly = np.linspace(p0[1], p1[1], 24).round().astype(int)
    if not 120 < gapm < 650 or h[ly, lx].min() < -14:
        continue
    v = p1 - p0; L = np.hypot(*v); nrm = np.array([-v[1], v[0]]) / L; bow = rng.choice([-1, 1]) * rng.uniform(0.10, 0.2) * L
    pts = np.array([p0 - 3 * v / L, p0 + 0.3 * v + 0.8 * bow * nrm, p0 + 0.7 * v + 0.8 * bow * nrm, p1 + 3 * v / L])
    tck, _ = splprep([pts[:, 0], pts[:, 1]], s=0, k=3); bx, by = splev(np.linspace(0, 1, 120), tck); w = rng.uniform(1.7, 2.6)
    for j, (x, y) in enumerate(zip(bx, by)):
        ww = w * (1.25 - 0.5 * np.sin(np.pi * j / 119)); dr2.ellipse([x - ww, y - ww, x + ww, y + ww], fill=255)
    n_bar += 1
bars = ndi.gaussian_filter((np.asarray(im2) > 127).astype(float), 1.2) > 0.5
h = np.where(bars, np.maximum(h, 1.6), h); sand = sand | bars
# mud settles in the sheltered water; the open sea floor deepens steadily away from the shore
water = h <= 0
exposed = np.cumprod(water, axis=1).astype(bool)                 # water the western swell reaches directly
exposed = ndi.binary_dilation(exposed, iterations=3) & water
lab, _ = ndi.label(water); tidal = lab == lab[NY // 2, 2]
inner = tidal & ~exposed
ds = ndi.distance_transform_edt(water) * DX                      # metres from the nearest shore
mud = -np.minimum(1.5 + 0.012 * ds + 4.0 * np.exp(-(d_main / 0.35) ** 2), 15.0)   # flats near shore, a tide-scoured channel mid-stream
h = np.where(inner & (h < mud), mud, h)
off = ndi.distance_transform_edt(water) * DX
shoreface = -(1.0 + 0.011 * off)
h = np.where(exposed, ndi.gaussian_filter(np.where(exposed, np.minimum(h, shoreface) * 0.5 + shoreface * 0.5, h), 5), h)
h = np.where(water & (h > -0.6), -0.6, h)
# salt marsh grows on sheltered shallows and low shores; tidal creeks stay open through it
tide_w = h <= 0; lab, _ = ndi.label(tide_w); tidal = lab == lab[NY // 2, 2]
opn = ndi.gaussian_filter(tide_w.astype(np.float32), 14)
near_tide = ndi.gaussian_filter(tidal.astype(np.float32), 10) > 0.05
calm = ~ndi.binary_dilation(exposed, iterations=25)
marsh = ndi.binary_opening((((h > -1.6) & (opn < 0.6)) | ((h > -3.0) & (opn < 0.42))) & (h < 1.3) & near_tide & calm & ~sand, iterations=1)   # fringes, and the silted heads of coves
creek = ndi.binary_dilation(marsh & (area > 1.5e6))
h = np.where(marsh, 0.8 + 0.15 * noise(4), h); h = np.where(marsh & creek, -1.0, h); marsh &= ~creek

# ------------------------------------------------------------------ 6. set in the old town
old = np.asarray(Image.open("../../inputs/new_vanton/old_town_mask_10m.png")) > 127
old = ndi.zoom(old.astype(np.float32), 0.5, order=1) > 0.5
wx, wy = px(*WALL)
edge_rows = np.where(old[:, -2])[0]; top = wy - int(edge_rows.mean()); left = wx - old.shape[1]
town = np.zeros((NY, NX), bool); town[top:top + old.shape[0], left:left + old.shape[1]] = old
landward = (xx - wx > -2) & (np.abs(yy - wy) < 5 + 1.15 * (xx - wx + 2))      # the neck: a wedge opening inland from the wall
moat = (ndi.distance_transform_edt(~town) < 8.5) & ~landward
natural = h.copy()
h = np.where(moat & ~town, np.minimum(h, -4.0), h)
h = np.where(town, 7.0, h)
neck = (xx >= wx - 1) & (xx < wx + 12) & (np.abs(yy - wy) < 4 + 0.5 * (xx - wx))
h = np.where(neck, np.maximum(h, 6.5), h)
soft = ndi.gaussian_filter(np.where(town, 7.0, h), 1.6)
h = np.where(town, 7.0, np.where(ndi.distance_transform_edt(~town) < 14, soft, h))   # round the join outside the old town itself

marsh &= ~town & (h > 0)
# fresh-water ponds: hollows with no outlet fill to their rim
g = np.maximum(h, 0); seed = np.full_like(g, g.max()); seed[0, :], seed[-1, :], seed[:, 0], seed[:, -1] = g[0, :], g[-1, :], g[:, 0], g[:, -1]; seed[h <= 0] = 0
pond_surface = reconstruction(seed, g, method="erosion")
pond = ndi.binary_opening((pond_surface - g > 0.6) & (h > 0) & ~town, iterations=1)
np.savez_compressed("stages.npz", marsh=marsh, pond=pond, pond_surface=pond_surface, sand=sand, rivers=stage_rivers, ice=stage_ice, ice_mask=ice_mask, lake_bed=stage_lake[0], lake_surface=stage_lake[1],
                    drowned=stage_drowned, today=h, natural=natural, town=town, area=area, material=material, margin_dm=dm)
print("drumlins", n_dr, "| kettles", n_kettle, "| sand bars", n_bar, "| marsh km2", round(float(marsh.sum()) * DX * DX / 1e6, 2), "| ponds", int(ndi.label(pond)[1]), "| spits", spits, "| land fraction", round(float((h > 0).mean()), 3), "| natural land at the wall:", bool(natural[wy, wx + 3] > 0),
      "| natural ground under the old town above sea:", round(float((natural[town] > 0).mean()), 2))
