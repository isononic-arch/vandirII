"""Vandir II layout study: place the landmasses, set latitudes, first-pass wind and wetness.

Inputs: masks1024.npz (landmass masks traced from the world shape).
Outputs: layout_study.png, layout_numbers.json
All distances in km. Canvas resolution RES km per pixel.
"""
import json
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
from matplotlib.colors import to_rgb

RES = 0.25                 # km per canvas pixel
SRC_KM = 0.125 * (2.556 / 2.56)   # km per source pixel after the 2.556x enlargement
LAT_N, LAT_S = 61.0, 22.0  # latitude of the northernmost land and the southernmost atoll

m = dict(np.load("masks1024.npz"))

# Offsets in km applied to each landmass after enlargement (x east, y south).
OFFSET = {
    "blue":   (0.0, 0.0),      # anchor: New Vanton's landmass
    "red":    (0.0, 0.0),      # keeps the tight strait with blue
    "orange": (-2.0, 7.0),     # opens the southern channel
    "purple": (29.0, -5.0),    # opens the inner sea
    "south":  (8.0, 34.0),     # island arc well offshore
}
# Proposed mountain spines, in source-pixel coordinates of each landmass.
RANGES = {
    "red":    [[(300, 60), (282, 140), (290, 230), (322, 310), (385, 372)]],
    "blue":   [[(222, 402), (252, 468), (300, 522), (352, 566)]],
    "orange": [[(140, 735), (212, 778), (292, 805)], [(212, 778), (228, 860)]],
    "purple": [[(606, 468), (622, 560), (652, 652), (684, 742), (704, 822)]],
}
NV_SRC = (194.6, 430.1)                      # New Vanton, source pixels (on blue)
RIV_SRC = [(288, 476), (330, 532)]           # candidate valleys for Rivsloekr (on blue)

pad = 20.0  # km of sea around everything


def to_canvas_pts(pts, key):
    ox, oy = OFFSET[key]
    return [((x * SRC_KM + ox - X0) / RES, (y * SRC_KM + oy - Y0) / RES) for x, y in pts]


# ---- canvas extents -------------------------------------------------------
boxes = {}
for k, mk in m.items():
    ys, xs = np.where(mk)
    ox, oy = OFFSET[k]
    boxes[k] = (xs.min() * SRC_KM + ox, xs.max() * SRC_KM + ox, ys.min() * SRC_KM + oy, ys.max() * SRC_KM + oy)
# atoll chain continuing east-south-east from the island arc (proposed new land)
arc = boxes["south"]
ATOLLS = [(arc[1] + 14 + i * 17.0, arc[3] - 6 + i * 4.5, 2.2 + 0.5 * ((i * 7) % 3)) for i in range(5)]
X0 = min(b[0] for b in boxes.values()) - pad
X1 = max(max(b[1] for b in boxes.values()), max(a[0] + a[2] for a in ATOLLS)) + pad
Y0 = min(b[2] for b in boxes.values()) - pad
Y1 = max(max(b[3] for b in boxes.values()), max(a[1] + a[2] for a in ATOLLS)) + pad
W, H = int((X1 - X0) / RES), int((Y1 - Y0) / RES)

land = np.zeros((H, W), bool)
owner = np.zeros((H, W), np.uint8)
names = list(m)
zoom = SRC_KM / RES
for i, k in enumerate(names):
    big = ndi.zoom(m[k].astype(np.float32), zoom, order=1) > 0.5
    ox, oy = OFFSET[k]
    px, py = int(round((ox - X0) / RES)), int(round((oy - Y0) / RES))
    h, w = big.shape
    sub = land[py:py + h, px:px + w]
    sub |= big
    owner[py:py + h, px:px + w][big] = i + 1
yy, xx = np.mgrid[0:H, 0:W]
atoll_mask = np.zeros((H, W), bool)
for ax_, ay_, ar_ in ATOLLS:
    d = np.hypot(xx * RES + X0 - ax_, yy * RES + Y0 - ay_)
    ring = (d < ar_) & (d > ar_ - 0.5) & (((np.arctan2(yy * RES + Y0 - ay_, xx * RES + X0 - ax_) * 3 + ax_) % 6.283) > 1.1)
    atoll_mask |= ring
land |= atoll_mask

# ---- latitude -------------------------------------------------------------
ys_land = np.where(land.any(1))[0]
ytop, ybot = ys_land.min(), ys_land.max()
lat_row = LAT_N + (np.arange(H) - ytop) / (ybot - ytop) * (LAT_S - LAT_N)
lat = np.repeat(lat_row[:, None], W, 1)

# ---- ranges raster --------------------------------------------------------
rng_mask = np.zeros((H, W), bool)
range_lines = []
for k, lines in RANGES.items():
    for line in lines:
        pts = to_canvas_pts(line, k)
        range_lines.append(pts)
        for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
            n = int(max(abs(xb - xa), abs(yb - ya))) + 1
            xs = np.linspace(xa, xb, n).round().astype(int)
            ys = np.linspace(ya, yb, n).round().astype(int)
            rng_mask[ys, xs] = True
rng_mask = ndi.binary_dilation(rng_mask, iterations=5) & land


# ---- first-pass wetness: upwind distance over land plus range crossings ----
def upwind(theta_from_deg, steps=220):
    th = np.deg2rad(theta_from_deg)
    dx, dy = np.sin(th), -np.cos(th)
    dist = np.zeros((H, W), np.float32)
    crossed = np.zeros((H, W), np.float32)
    for s in range(1, steps + 1):
        sx, sy = int(round(s * dx)), int(round(s * dy))
        l = np.zeros((H, W), bool)
        r = np.zeros((H, W), bool)
        ys0, ys1 = max(0, -sy), min(H, H - sy)
        xs0, xs1 = max(0, -sx), min(W, W - sx)
        l[ys0:ys1, xs0:xs1] = land[ys0 + sy:ys1 + sy, xs0 + sx:xs1 + sx]
        r[ys0:ys1, xs0:xs1] = rng_mask[ys0 + sy:ys1 + sy, xs0 + sx:xs1 + sx]
        dist += l * RES
        crossed = np.maximum(crossed, r)
    return dist, crossed


dw, cw = upwind(305)   # westerlies: from the north-west
dt, ct = upwind(65)    # trade winds: from the east-north-east
L = 16.0
wet_w = np.exp(-(dw + 26 * cw) / L)
wet_t = np.exp(-(dt + 26 * ct) / L)
w_west = np.clip((lat - 29) / 8, 0, 1)
w_trade = 1 - w_west
base = np.interp(lat, [22, 27, 32, 38, 46, 61], [0.85, 0.7, 0.42, 0.62, 0.95, 1.0])
wet = base * (w_west * wet_w + w_trade * wet_t)
wet = np.clip(0.12 + 0.95 * wet, 0, 1)
wet = ndi.gaussian_filter(wet, 6)

# ---- colours --------------------------------------------------------------
anch_lat = [22, 30, 40, 50, 61]
wet_cols = [to_rgb(c) for c in ["#2f8f4e", "#3f9a55", "#3f8f47", "#3d7f55", "#4f7f6b"]]
dry_cols = [to_rgb(c) for c in ["#c9b579", "#dcc592", "#c9bd7c", "#9aa377", "#8b9a80"]]
wc = np.stack([np.interp(lat, anch_lat, [c[i] for c in wet_cols]) for i in range(3)], -1)
dc = np.stack([np.interp(lat, anch_lat, [c[i] for c in dry_cols]) for i in range(3)], -1)
t = np.clip((wet - 0.2) / 0.6, 0, 1)[..., None]
land_rgb = dc * (1 - t) + wc * t
dsea = ndi.distance_transform_edt(~land) * RES
shelf = np.exp(-dsea / 5.0)[..., None]
sea_rgb = np.array(to_rgb("#143a63")) * (1 - shelf) + np.array(to_rgb("#3f7fb0")) * shelf
img = np.where(land[..., None], land_rgb, sea_rgb)
edge = ndi.binary_dilation(land) & ~land
img[edge] = to_rgb("#e9dfc0")

# ---- measurements ---------------------------------------------------------
def gap(a, b):
    ma, mb = owner == names.index(a) + 1, owner == names.index(b) + 1
    d = ndi.distance_transform_edt(~ma)
    dd = np.where(mb, d, 1e9)
    iy, ix = np.unravel_index(np.argmin(dd), dd.shape)
    ind = ndi.distance_transform_edt(~ma, return_indices=True)[1]
    return float(dd.min() * RES), (ix, iy), (int(ind[1][iy, ix]), int(ind[0][iy, ix]))


gaps = {f"{a}-{b}": gap(a, b) for a, b in [("red", "blue"), ("blue", "orange"), ("blue", "purple"), ("red", "purple"), ("orange", "purple"), ("orange", "south"), ("purple", "south")]}
nv = to_canvas_pts([NV_SRC], "blue")[0]
riv = to_canvas_pts(RIV_SRC, "blue")
lat_at = lambda p: float(lat_row[int(p[1])])
numbers = {
    "canvas_km": [round((X1 - X0), 1), round((Y1 - Y0), 1)],
    "land_extent_km": [round(float(np.ptp(np.where(land.any(0))[0])) * RES, 1), round((ybot - ytop) * RES, 1)],
    "land_km2": round(float(land.sum() * RES * RES), 0),
    "gaps_km": {k: round(v[0], 1) for k, v in gaps.items()},
    "new_vanton_lat": round(lat_at(nv), 1),
    "lat_ranges": {k: [round(float(lat_row[np.where((owner == i + 1).any(1))[0].min()]), 1), round(float(lat_row[np.where((owner == i + 1).any(1))[0].max()]), 1)] for i, k in enumerate(names)},
    "km_per_degree": round((ybot - ytop) * RES / (LAT_N - LAT_S), 2),
}
json.dump(numbers, open("layout_numbers.json", "w"), indent=1)
print(json.dumps(numbers, indent=1))

# ---- figure ---------------------------------------------------------------
FW = 12.0
MAPH = FW * 0.91 * H / W
TOP, BOT = 1.25, 2.9
FH = MAPH + TOP + BOT
fig = plt.figure(figsize=(FW, FH), dpi=110, facecolor="#f6f2e8")
ax = fig.add_axes([0.07, BOT / FH, 0.91, MAPH / FH])
ax.imshow(img, interpolation="bilinear")
ax.set_xlim(0, W); ax.set_ylim(H, 0)
ax.set_xticks([])
lt = [60, 55, 50, 45, 40, 35, 30, 25]
ax.set_yticks([np.interp(v, lat_row[::-1], np.arange(H)[::-1]) for v in lt])
ax.set_yticklabels([f"{v}°N" for v in lt], fontsize=13)
for v in lt:
    ax.axhline(np.interp(v, lat_row[::-1], np.arange(H)[::-1]), color="white", lw=0.5, alpha=0.18)
for s in ax.spines.values():
    s.set_visible(False)

# ranges
for pts in range_lines:
    for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
        n = max(2, int(np.hypot(xb - xa, yb - ya) / 14))
        for f in np.linspace(0, 1, n):
            x, y = xa + (xb - xa) * f, ya + (yb - ya) * f
            snowy = lat_row[int(y)] > 52
            ax.plot(x, y, marker="^", ms=11, mfc="white" if snowy else "#6b5a4a", mec="#3a2f28", mew=0.9, zorder=4)

# view-distance circle in the inner sea
gbp = gaps["blue-purple"]
cx, cy = (gbp[1][0] + gbp[2][0]) / 2, (gbp[1][1] + gbp[2][1]) / 2 + 40
ax.add_patch(Circle((cx, cy), 16.4 / RES, fill=False, ls=(0, (4, 4)), lw=1.6, ec="white", alpha=0.85, zorder=5))
ax.text(cx, cy + 16.4 / RES + 9, "16 km view distance", color="white", fontsize=11, ha="center", va="top", style="italic")

# gap lines
for key in ["red-blue", "blue-orange", "blue-purple", "red-purple", "orange-south"]:
    dkm, p1, p2 = gaps[key]
    ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color="white", lw=1.8, zorder=6)
    off = {"red-blue": (12, -4), "red-purple": (6, -22), "blue-purple": (-10, 10), "blue-orange": (12, 0), "orange-south": (14, 6)}[key]
    ax.annotate(f"{dkm:.0f} km", ((p1[0] + p2[0]) / 2, (p1[1] + p2[1]) / 2), xytext=off, textcoords="offset points", color="white", fontsize=13, weight="bold", zorder=7)

# winds
def wind(x, y, deg, label):
    th = np.deg2rad(deg)
    dx, dy = -np.sin(th) * 70, np.cos(th) * 70
    ax.add_patch(FancyArrowPatch((x, y), (x + dx, y + dy), arrowstyle="-|>", mutation_scale=26, lw=3, color="#ffe9a8", zorder=6))
    ax.text(x, y - 12, label, color="#ffe9a8", fontsize=12, ha="center", va="bottom", weight="bold")


wind(70, np.interp(52, lat_row[::-1], np.arange(H)[::-1]), 305, "westerlies")
wind(70, np.interp(42, lat_row[::-1], np.arange(H)[::-1]), 305, "westerlies")
wind(W - 150, np.interp(25.5, lat_row[::-1], np.arange(H)[::-1]), 65, "trade winds")

# numbered callouts
def pt(key, sx, sy):
    return to_canvas_pts([(sx, sy)], key)[0]


calls = [
    (1, pt("red", 255, 120), "Fjords and alpine north"),
    (2, nv, "New Vanton"),
    (3, riv[0], "Rivsloekr valley (two candidates)"),
    (3, riv[1], None),
    (4, pt("purple", 548, 560), "Wet western slopes"),
    (5, pt("purple", 800, 600), "Dry rain-shadow basin"),
    (6, pt("purple", 560, 800), "Swamp forest and delta lowlands"),
    (7, pt("orange", 215, 778), "Volcanic island: wet north-west, dry south-east"),
    (8, ((ATOLLS[2][0] - X0) / RES, (ATOLLS[2][1] - Y0) / RES - 26), "Island arc and atolls"),
]
for n, (x, y), _ in calls:
    ax.add_patch(Circle((x, y), 13, fc="#fffdf5", ec="#222", lw=1.4, zorder=8))
    ax.text(x, y + 0.5, str(n), ha="center", va="center", fontsize=13, weight="bold", zorder=9)

# scale bar
sb = 25 / RES
ax.plot([W - sb - 40, W - 40], [H - 40, H - 40], color="white", lw=4, solid_capstyle="butt")
ax.text(W - 40 - sb / 2, H - 52, "25 km", color="white", ha="center", va="bottom", fontsize=13, weight="bold")

fig.text(0.07, 1 - 0.25 / FH, "Vandir II layout study (proposal)", fontsize=22, weight="bold", va="top")
fig.text(0.07, 1 - 0.75 / FH, "Same four landmasses, about 2.6 times larger, with seas opened between them. Green is wet, tan is dry.", fontsize=12.5, va="top", color="#333")
leg = fig.add_axes([0.07, 0.0, 0.91, (BOT - 0.15) / FH]); leg.axis("off")
seen = []
for n, _, label in calls:
    if label and n not in [q[0] for q in seen]:
        seen.append((n, label))
for i, (n, label) in enumerate(seen):
    col, row = i % 2, i // 2
    x, y = 0.02 + col * 0.5, 0.88 - row * 0.19
    leg.text(x, y, str(n), ha="center", va="center", fontsize=12, weight="bold", transform=leg.transAxes, bbox=dict(boxstyle="circle,pad=0.3", fc="#fffdf5", ec="#222", lw=1.2))
    leg.text(x + 0.03, y, label, va="center", fontsize=13, transform=leg.transAxes)
leg.text(0.005, 0.07, "Triangles are proposed mountain spines (white where snow lasts). White lines are the narrowest crossings.", fontsize=11.5, color="#444", transform=leg.transAxes)
fig.savefig("layout_study.png", facecolor=fig.get_facecolor())
print("saved", W, H)
