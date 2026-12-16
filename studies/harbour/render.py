"""Measure and draw the simulated harbour. Reads stages.npz; writes harbour_sim.png, harbour_history.png, harbour_sim_metrics.json."""
import json
import numpy as np
from scipy import ndimage as ndi
from skimage import measure
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LightSource, LinearSegmentedColormap, to_rgb

DX, X_OFF = 20.0, 3.5
d = np.load("stages.npz")
h, town, dm, area = d["today"], d["town"], d["margin_dm"], d["area"]
NY, NX = h.shape
yy, xx = np.mgrid[0:NY, 0:NX]
land = h > 0
km = lambda cells: cells * DX / 1000

# ------------------------------------------------------------ where things are
sea = ~land
lab, _ = ndi.label(sea); connected = lab == lab[NY // 2, 2]
coast_x = np.array([np.argmax(land[y]) if land[y].any() else NX - 1 for y in range(NY)])
line_x = ndi.gaussian_filter1d(ndi.median_filter(coast_x, 401, mode="nearest").astype(float), 40)
open_sea = connected & (xx < line_x[:, None] - 2)             # water seaward of the outer shore and the spit
ys_t, xs_t = np.where(town)
POINTS = {"fort tip": (xs_t.min() - 3, int(ys_t[xs_t == xs_t.min()].mean())), "north quay": (int(xs_t.mean()), ys_t.min() - 3), "south quay": (int(xs_t.mean()), ys_t.max() + 3)}

def ray(p, deg):
    th = np.deg2rad(deg); ux, uy = np.sin(th), -np.cos(th); t = 0
    while True:
        t += 1; x, y = int(round(p[0] + ux * t)), int(round(p[1] + uy * t))
        if x < 1 or y < 1 or x >= NX - 1 or y >= NY - 1:
            return ("edge", t * DX)
        if open_sea[y, x]:
            return ("ocean", t * DX)
        if land[y, x]:
            return ("land", t * DX)

shelter = {}
for name, p in POINTS.items():
    res = {dg: ray(p, dg) for dg in range(360)}
    opened = [dg for dg, r in res.items() if r[0] == "ocean"]
    closed = [r[1] for r in res.values() if r[0] == "land"]
    shelter[name] = {"open_arc_deg": len(opened), "longest_enclosed_fetch_km": round(max(closed) / 1000, 2), "nw_fetch_km": round(res[315][1] / 1000, 2) if res[315][0] == "land" else None}
wave = lambda F, U=20.0: 0.0016 * U * (F / 9.81) ** 0.5

trunk = area > 3e7
cross = np.where(trunk & (np.abs(dm) < 0.05))                  # where the river crosses the moraine crest
ny_, nx_ = int(np.median(cross[0])), int(np.median(cross[1]))
def water_run(mask, x, y, axis):
    line = mask[:, x] if axis == 0 else mask[y, :]; c = y if axis == 0 else x
    a = c
    while a > 0 and line[a - 1]: a -= 1
    b = c
    while b < len(line) - 1 and line[b + 1]: b += 1
    return b - a + 1
narrows = min(water_run(sea, x, int(np.median(np.where(trunk[:, x])[0])), 0) for x in range(nx_ - 8, nx_ + 9) if trunk[:, x].any())
wx = xs_t.max() + 1; wy = int(ys_t[xs_t == xs_t.max()].mean())
def river_width(x_cells_east, north=True):
    x = wx + x_cells_east; col = sea[:, x]; runs = np.where(np.diff(np.r_[0, col.astype(int), 0]) != 0)[0]
    segs = [(a, b) for a, b in zip(runs[::2], runs[1::2]) if b - a > 8]
    segs = [s_ for s_ in segs if (s_[1] <= wy if north else s_[0] >= wy)]
    seg = max(segs, key=lambda s_: s_[1] if north else -s_[0])
    return seg[1] - seg[0]
upper = connected & (dm > 0.15) & (xx < wx + 5)
labl, nl = ndi.label(land); szl = ndi.sum(land, labl, range(1, nl + 1)); big_l = int(np.argmax(szl)) + 1
cen = ndi.center_of_mass(land, labl, range(1, nl + 1))
islands = [float(a) * DX * DX / 1e4 for i, a in enumerate(szl) if i + 1 != big_l and 10 <= a <= 3750 and dm[int(cen[i][0]), int(cen[i][1])] > 0.2 and not town[labl == i + 1].any()]
marsh, pond = d["marsh"], d["pond"]
lower = connected & (dm < -0.15) & ~open_sea
def ridge_width(k_km):
    col = land[:, wx + int(k_km * 50)]; lab1, _ = ndi.label(col)
    return round(km(int((lab1 == lab1[wy]).sum())), 2) if lab1[wy] else 0.0
ridge_w = {f"{k} km east of the wall": ridge_width(k) for k in (0.5, 1, 2, 3)}

def straight_runs(mask, window=30, tol=0.3):
    hits = []
    for cont in measure.find_contours(mask.astype(float), 0.5):
        if len(cont) < window * 2: continue
        s = np.r_[0, np.cumsum(np.hypot(*np.diff(cont, axis=0).T))]; i = 0
        while i < len(cont):
            j = np.searchsorted(s, s[i] + window)
            if j >= len(cont): break
            seg = cont[i:j + 1]; a, b = seg[0], seg[-1]; ch = b - a; L = np.hypot(*ch)
            if L > window * 0.8:
                dev = np.abs((seg[:, 0] - a[0]) * ch[1] - (seg[:, 1] - a[1]) * ch[0]) / L
                my, mx = int(seg[len(seg) // 2][0]), int(seg[len(seg) // 2][1])
                if dev.max() < tol and 6 < mx < NX - 7 and 6 < my < NY - 7 and not ndi.binary_dilation(town, iterations=4)[my, mx]:
                    hits.append((mx, my)); i = j; continue
            i += 6
    return hits
flags = straight_runs(land)
metrics = {"shelter": shelter, "wave_at_fort_worst_m": round(wave(shelter["fort tip"]["longest_enclosed_fetch_km"] * 1000), 2),
           "narrows_width_km": round(km(narrows), 2), "main_river_width_km_2km_east": round(km(river_width(100, True)), 2), "south_strait_width_km_2km_east": round(km(river_width(100, False)), 2),
           "upper_bay_km2": round(float(upper.sum()) * DX * DX / 1e6, 1), "outer_bay_km2": round(float(lower.sum()) * DX * DX / 1e6, 1),
           "ridge_width_km": ridge_w, "moraine_crest_m": round(float(np.percentile(h[(np.abs(dm) < 0.1) & land], 90)), 0),
           "islands_in_the_upper_bay": len(islands), "largest_island_ha": round(max(islands), 0) if islands else 0, "salt_marsh_km2": round(float(marsh.sum()) * DX * DX / 1e6, 2),
           "ponds_and_lakes": int(ndi.label(pond)[1]), "ponds_and_lakes_km2": round(float(pond.sum()) * DX * DX / 1e6, 2),
           "natural_ground_under_old_town_above_sea": round(float((d["natural"][town] > 0).mean()), 2),
           "straight_runs_600m_within_6m": len(flags), "straight_run_positions": flags, "domain_km": [km(NX), km(NY)]}
json.dump(metrics, open("harbour_sim_metrics.json", "w"), indent=1)
print(json.dumps({k: v for k, v in metrics.items() if k != "straight_run_positions"}, indent=1)); print("flags", flags[:12])

# ------------------------------------------------------------ main map
land_cm = LinearSegmentedColormap.from_list("land", ["#8fae6b", "#6f9a58", "#5c8a4e", "#7d8f55", "#a39a6a", "#b9a98a"])
sea_cm = LinearSegmentedColormap.from_list("sea", ["#0f2f55", "#1d4f82", "#3f7fb0", "#7fb3d2"])
ls = LightSource(azdeg=315, altdeg=40)
def paint(hh, lake=None):
    lrgb = land_cm(np.clip(hh / 95.0, 0, 1))[..., :3]
    shade = ls.hillshade(np.where(hh > 0, hh, 0), vert_exag=6, dx=DX, dy=DX)[..., None]
    lrgb = lrgb * (0.55 + 0.6 * shade)
    srgb = sea_cm(np.clip(1 + hh / 26.0, 0, 1))[..., :3]
    img = np.where((hh > 0)[..., None], np.clip(lrgb, 0, 1), srgb)
    beach = ndi.binary_dilation(hh <= 0, iterations=1) & (hh > 0) & (hh < 3.5)
    img[beach] = to_rgb("#e3d7a8")
    if lake is not None:
        img[lake] = to_rgb("#5d9cc4")
    return img
img = paint(h)
img[marsh] = to_rgb("#b9b770")
img[pond] = to_rgb("#5d9cc4"); img[town] = to_rgb("#c8553d")
FW = 10.0; MAPH = FW * 0.94 * NY / NX; FH = MAPH + 4.5
fig = plt.figure(figsize=(FW, FH), dpi=110, facecolor="#f6f2e8")
ax = fig.add_axes([0.03, 3.3 / FH, 0.94, MAPH / FH]); ax.imshow(img, interpolation="bilinear"); ax.axis("off")
P = lambda xk, yk: (int((xk + X_OFF) * 1000 / DX), int(yk * 1000 / DX))
MARKS_KM = json.load(open("labels.json"))
marks = {i + 1: P(*xy) for i, xy in enumerate(MARKS_KM)}
def biggest(mask):                                             # centre of the largest patch of a mask, as (x, y)
    lb, n = ndi.label(mask)
    if not n: return None
    k = int(np.argmax(ndi.sum(mask, lb, range(1, n + 1)))) + 1; cy, cx = ndi.center_of_mass(lb == k); return int(cx), int(cy)
isl_mask = land & np.isin(labl, [i + 1 for i, a in enumerate(szl) if 10 <= a <= 3750]) & (dm > 0.2) & ~np.isin(labl, np.unique(labl[town]))
for n, pos, off in [(5, biggest(ndi.binary_dilation(isl_mask, iterations=12)), (0, 0)), (6, (nx_, ny_), (0, 0)), (8, biggest(lower), (0, 0)), (9, biggest(d["sand"] & (dm < -1)), (-26, 0)),
                    (14, biggest(marsh & (np.hypot(xx - wx, yy - wy) < 230) & (dm > 0.3)), (0, -24)), (15, biggest(pond), (0, 0))]:
    if pos: marks[n] = (pos[0] + off[0], pos[1] + off[1])
marks = [(n, x, y) for n, (x, y) in sorted(marks.items())]
for n, x, y in marks:
    ax.text(x, y, str(n), ha="center", va="center", fontsize=12, weight="bold", zorder=9, bbox=dict(boxstyle="circle,pad=0.3", fc="#fffdf5", ec="#222", lw=1.2))
ax.annotate("", xy=(70, 92), xytext=(22, 44), arrowprops=dict(arrowstyle="-|>", lw=3, color="#ffe9a8", mutation_scale=24))
ax.text(22, 34, "wind and swell", color="#ffe9a8", fontsize=12, weight="bold")
sb = 2000 / DX
ax.plot([NX - sb - 30, NX - 30], [NY - 30, NY - 30], color="white", lw=4, solid_capstyle="butt")
ax.text(NX - 30 - sb / 2, NY - 40, "2 km", color="white", ha="center", va="bottom", fontsize=13, weight="bold")
fig.text(0.03, 1 - 0.25 / FH, "New Vanton harbour, simulated (proposal)", fontsize=19, weight="bold", va="top")
fig.text(0.03, 1 - 0.72 / FH, "Rivers, ice, a moraine lake, rising sea, drifting sand and marsh, run in that order. The old town, in red, is set in afterwards.", fontsize=10.5, va="top", color="#333")
items = ["Old town and fort, as built", "Main river, a drowned glacial trough", "Southern strait", "Upper bay", "Drumlin islands", "The narrows, cut through the moraine",
         "End moraine hills", "Outer bay", "Sand spit", "Outwash plain and its meltwater valleys", "Bedrock ridge behind the old town", "Hard-rock sill: cliffs along the river",
         "North arm, behind the sill", "Salt marsh", "Lakes held behind the moraine", "Drumlin country"]
leg = fig.add_axes([0.03, 0, 0.94, 3.2 / FH]); leg.axis("off")
for i, text in enumerate(items):
    col, row = i % 2, i // 2
    x, y = 0.025 + col * 0.5, 0.94 - row * 0.122
    leg.text(x, y, str(i + 1), ha="center", va="center", fontsize=11, weight="bold", transform=leg.transAxes, bbox=dict(boxstyle="circle,pad=0.3", fc="#fffdf5", ec="#222", lw=1.1))
    leg.text(x + 0.04, y, text, va="center", fontsize=11.5, transform=leg.transAxes)
fig.savefig("harbour_sim.png", facecolor=fig.get_facecolor())

# ------------------------------------------------------------ history strip
fig, axs = plt.subplots(2, 2, figsize=(10, 11.6), dpi=100, facecolor="#f6f2e8")
lake = (d["lake_surface"] - d["lake_bed"] > 0.5) & (d["lake_bed"] > -22) & (d["margin_dm"] > -0.3)
panels = [(paint(d["rivers"] + 22), "1. Rivers cut valleys while the sea stands low"), (paint(d["ice"] + 22), "2. Ice deepens them and leaves a moraine"),
          (paint(d["lake_bed"] + 22, lake), "3. Meltwater ponds behind the moraine"), (img, "4. The gap is cut, the sea rises, sand drifts")]
for a, (im_, title) in zip(axs.ravel(), panels):
    a.imshow(im_, interpolation="bilinear"); a.set_title(title, fontsize=12.5, loc="left", weight="bold"); a.axis("off")
ice = d["ice_mask"]
axs[0, 1].contour(ice, [0.5], colors="white", linewidths=1.6, linestyles="--"); axs[0, 1].text(NX * 0.62, 60, "ice covered this side", color="white", fontsize=11, style="italic")
fig.subplots_adjust(left=0.02, right=0.98, top=0.95, bottom=0.02, wspace=0.04, hspace=0.09)
fig.savefig("harbour_history.png", facecolor=fig.get_facecolor())
