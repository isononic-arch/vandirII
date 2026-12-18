"""West's windward coast as a drowned hilly landscape, for build.py (third design, 18 December). PROPOSAL.

Nick on the second design: "the finger harbors feel less like fingers and more... idk natural to life? I don't love
them rn". The pieces were long even-width strips drawn one by one. A real drowned coast is the outline of hilly ground
cut at the height the sea rose to, so this file builds a hilly surface first and draws the coast as its zero contour:

    S(x, y) = trend (high inland, low offshore) + fractal hills + a big island's swell
              - New Vanton's drowned valley (crooked channel, narrows, basin, side arms) - a few river valleys (rias)

Where S > 0 is land, where S > HILL its hilly core. Every outline comes from that one surface, so headlands are fat
and lumpy, coves sit between them, inlets fork and taper inland because they are valleys, and islands are the tops of
the same hills standing offshore. The model then erodes, floods and cuts the coast as it does any other. Only the
harbour water is also drawn as its own sinking piece, so it stays open where the city needs it.

All positions are world km (x east, y south), as on the run's maps. `pieces()` returns build.py's tuples.
Preview without a run: python3 studies/layout/outer_shapes/west_coast.py OUT.png
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi
from skimage import measure

STEP = 0.1                                       # km per cell of the design surface
X0, X1, Y0, Y1 = -96.0, -73.0, -43.0, -6.0
HILL = 1.0                                       # S above this is the hilly core
SEED = 61

# where the coast would run without hills: x of the coast at each y (the land pushed out west, fat and uneven)
COAST = [(-43, -79.0), (-40, -80.5), (-37.5, -83.0), (-35, -83.6), (-33, -85.0), (-31.5, -86.4), (-29.5, -86.0), (-27.5, -87.6), (-25.5, -89.4),
         (-23.5, -89.6), (-21.5, -88.2), (-20.0, -87.4), (-18.5, -89.2), (-16.5, -90.0), (-14.5, -88.6), (-13.0, -87.4), (-11.5, -88.6),
         (-10.0, -87.0), (-8.5, -83.0), (-6, -78.0)]
# New Vanton's drowned valley, mouth to head: (x, y, half-width km of the valley floor, depth of the cut)
VALLEY = [(-88.6, -29.6, 1.3, 2.2), (-87.0, -29.9, 1.15, 2.2), (-85.6, -29.6, 1.0, 2.1), (-84.2, -30.1, 0.95, 2.0), (-82.9, -29.7, 0.95, 2.0),
          (-81.8, -29.3, 0.62, 1.8),                                   # the narrows, where the granite ridge crosses
          (-80.9, -29.3, 0.55, 1.8), (-79.8, -29.0, 1.3, 2.0), (-78.6, -29.2, 1.6, 2.1), (-77.4, -28.8, 1.2, 1.9),
          (-76.2, -28.4, 0.7, 0.6), (-75.0, -28.0, 0.35, -1.6), (-73.6, -27.6, 0.25, -2.4)]   # the river valley above the head
ARMS = [  # side valleys, tapering inland: (points, half-width at the mouth, depth at the mouth)
    ([(-79.0, -30.4), (-78.4, -31.6), (-77.6, -32.4)], 1.0, 1.8),                          # a cove north-east off the basin
    ([(-77.6, -27.8), (-77.0, -26.7), (-76.2, -26.1)], 1.0, 1.8),                          # a cove south-east off the basin
    ([(-86.8, -32.6), (-85.6, -33.2), (-84.6, -33.4)], 0.9, 1.6),                          # the arm behind the city (Halifax's Northwest Arm)
    ([(-84.0, -28.9), (-83.4, -28.0), (-82.6, -27.6)], 0.7, 1.4),                          # a cove on the south shore
]
RIAS = [  # river valleys the sea rose into, on the foreland, tapering inland (at 64 m cells the model fills most of them
          # with river flats, which is what real ria heads hold; their mouths stay as bays)
    ([(-89.6, -20.6), (-87.4, -20.2), (-86.4, -20.6), (-85.4, -19.6), (-84.6, -19.4), (-83.4, -18.4)], 1.4, 2.0),
    ([(-89.4, -14.0), (-87.8, -13.6), (-86.6, -13.4), (-85.4, -12.6)], 1.3, 1.8),
]
SOUNDS = [  # drowned strike valleys open at both ends: the sound behind the big island. Long Island Sound, the Strait of Georgia
    ([(-88.8, -31.4), (-87.8, -33.2), (-87.2, -35.2), (-86.6, -37.4), (-86.2, -39.4), (-85.6, -41.4)], 1.5, -0.7),
]
ISLAND = (-90.0, -35.8, 5.0, 2.2, -55, 3.3)      # the big island's swell: centre, half-length, half-width, turn, height
BAY = (-89.2, -28.8, 3.0, 0.5)                   # the outer bay's hollow: centre, radius, depth
BAY_ISLES = [(-89.6, -30.9, 0.7, 0.9), (-90.4, -28.4, 1.15, 1.4), (-87.9, -27.4, 0.85, 1.1), (-91.3, -31.6, 0.8, 1.0), (-86.9, -32.0, 0.6, 0.8)]   # Boston's harbour islands: (x, y, radius, top)   # Boston's harbour islands
CITY = (-83.4, -31.5, 2.2, 1.15, -10, 1.0)       # the city's ridge: centre, half-length, half-width, turn, height
RIDGE = [(-81.0, -32.6), (-81.6, -30.6), (-81.9, -28.4), (-81.5, -26.6)]   # the granite ridge the narrows cut through


def _grid():
    xs = np.arange(X0, X1 + 1e-6, STEP)
    ys = np.arange(Y0, Y1 + 1e-6, STEP)
    return np.meshgrid(xs, ys)


def _fractal(shape, rng):
    out = np.zeros(shape)
    for wl, amp in ((7.0, 0.85), (3.5, 0.55), (1.7, 0.32), (0.85, 0.16)):
        f = ndi.gaussian_filter(rng.standard_normal(shape), wl / STEP / 2.5, mode="reflect")
        out += amp * f / f.std()
    return out / 1.1


def _fine(shape, rng):
    out = np.zeros(shape)
    for wl, amp in ((1.6, 0.6), (0.8, 0.4)):
        f = ndi.gaussian_filter(rng.standard_normal(shape), wl / STEP / 2.5, mode="reflect")
        out += amp * f / f.std()
    return out


def _line_dist(X, Y, pts):
    """Distance to a polyline and the share of the way along it (0 at the first point) of the nearest place."""
    p = np.array(pts, float)
    best = np.full(X.shape, np.inf)
    t = np.zeros(X.shape)
    L = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(p, axis=0).T))])
    for i in range(len(p) - 1):
        a, b = p[i], p[i + 1]
        d = b - a
        u = np.clip(((X - a[0]) * d[0] + (Y - a[1]) * d[1]) / (d @ d), 0, 1)
        dist = np.hypot(X - a[0] - u * d[0], Y - a[1] - u * d[1])
        m = dist < best
        best[m] = dist[m]
        t[m] = (L[i] + u[m] * np.hypot(*d)) / L[-1]
    return best, t


def _ellipse(X, Y, cx, cy, a, b, turn):
    c, s = np.cos(np.deg2rad(turn)), np.sin(np.deg2rad(turn))
    u, v = (X - cx) * c + (Y - cy) * s, -(X - cx) * s + (Y - cy) * c
    return np.hypot(u / a, v / b)


def surface():
    X, Y = _grid()
    rng = np.random.default_rng(SEED)
    cy, cx = np.array(COAST).T
    S = 0.4 * (X - np.interp(Y, cy, cx))                                 # trend: up inland
    S = np.minimum(S + 0.5, 3.0)
    fine = _fine(X.shape, np.random.default_rng(SEED + 1))                  # small coves and points on every shore
    near = np.zeros(X.shape)                                                # calm the hills near the harbour, so it keeps its plan
    vp = np.array([(v[0], v[1]) for v in VALLEY])
    dv, tv = _line_dist(X, Y, vp)
    near = np.exp(-(dv / 2.2) ** 2)
    S += 0.75 * _fractal(X.shape, rng) * (1 - 0.6 * near)
    S -= 2.0 * np.maximum(0, -92.4 - X)                                      # New Vincentia keeps its open sea
    S -= 1.5 * np.maximum(0, -40.5 - Y)                                      # and the strait to North stays open
    S -= 1.2 * np.maximum(0, Y + 10.5) * (X < -78.5)                         # and the south bay keeps its shore
    for bx, by, br, bh in BAY_ISLES:
        k = np.exp(-(np.hypot(X - bx, Y - by) / br * np.clip(1 + 0.5 * fine, 0.3, 3)) ** 2.5)
        S = np.where(S < bh, S + k * (bh - S), S)
    r = _ellipse(X, Y, *ISLAND[:5])
    S += ISLAND[5] * np.exp(-r ** 4)                                        # a fat island, not a dome
    S -= BAY[3] * np.exp(-(np.hypot(X - BAY[0], Y - BAY[1]) / BAY[2]) ** 2)
    S += CITY[5] * np.exp(-_ellipse(X, Y, *CITY[:5]) ** 4)
    dr, _ = _line_dist(X, Y, RIDGE)
    S += 0.7 * np.exp(-(dr / 0.8) ** 2)
    # the valleys: S is pulled toward a level under the sea along each floor, so they drown whatever the trend; side
    # valleys and rias rise toward their heads, so they taper and end on land, as a drowned river valley does
    hw = np.interp(tv, np.linspace(0, 1, len(VALLEY)), [v[2] for v in VALLEY])
    lv = np.interp(tv, np.linspace(0, 1, len(VALLEY)), [-v[3] / 2 for v in VALLEY])
    k = np.exp(-(np.maximum(dv * (1 + 0.25 * fine) - 0.5 * hw, 0) / (0.5 * hw)) ** 2)
    S = np.where(S > lv, S + k * (lv - S), S)
    for pts, w, d in ARMS + RIAS:
        da, ta = _line_dist(X, Y, pts)
        w_ = w * (1 - 0.6 * ta)
        lv = -d / 2 + (d / 2 + 0.5) * ta                                     # under the sea at the mouth, above it at the head
        da = da + 0.45 * w_ * fine                                          # the valley sides wander
        k = np.exp(-(np.maximum(da - 0.5 * w_, 0) / (0.5 * w_)) ** 2)
        S = np.where(S > lv, S + k * (lv - S), S)
    for pts, w, lv in SOUNDS:
        da, _ = _line_dist(X, Y, pts)
        da = da + 0.45 * w * fine
        k = np.exp(-(np.maximum(da - 0.5 * w, 0) / (0.5 * w)) ** 2)
        S = np.where(S > lv, S + k * (lv - S), S)
    S += 0.3 * fine
    return X, Y, S, dv, fine


def _outlines(mask, min_km2, X, Y):
    lab, n = ndi.label(mask)
    out = []
    for p in measure.regionprops(lab):
        if p.area * STEP ** 2 < min_km2:
            continue
        m = ndi.binary_fill_holes(lab == p.label)
        c = max(measure.find_contours(np.pad(m, 1).astype(float), 0.5), key=len) - 1
        pts = np.stack([X0 + c[:, 1] * STEP, Y0 + c[:, 0] * STEP], 1)
        pts = pts[:: 2]                                                      # 0.2 km spacing is plenty
        out.append((float(p.area * STEP ** 2), pts.round(2).tolist(), bool(m[:, -1].any() or m[-1].any() or m[0].any())))
    return sorted(out, key=lambda t: -t[0])


# the old mainland: the pieces stop here, so the coast range and its foothills keep their own uplift
MAINLAND = [(-43, -77.5), (-38, -77.0), (-34, -76.0), (-32, -74.0), (-26, -74.0), (-24, -77.5), (-14, -77.5), (-10, -78.5), (-6, -79.0)]


def shapes():
    X, Y, S, dv, fine = surface()
    my, mx = np.array(MAINLAND).T
    inside = X < np.interp(Y, my, mx) + 0.6 * fine
    land = (S > 0) & inside
    main_lab, _ = ndi.label(land)
    ids = set(np.unique(np.concatenate([main_lab[:, -1], main_lab[0], main_lab[-1]]))) - {0}
    mainland = np.isin(main_lab, list(ids))
    isl = (S > -0.18) & inside & ~ndi.binary_dilation(mainland, iterations=3)      # islands drawn ~0.5 km wider: waves cut them back
    sd, _ = _line_dist(X, Y, SOUNDS[0][0])
    sound = ndi.binary_opening((S < 0) & (sd < 1.2) & inside, iterations=2)
    harbour = (S < 0) & (dv < 2.0) & (X > -87.6)
    hl, _ = ndi.label(harbour)
    biggest = np.argmax(np.bincount(hl.ravel())[1:]) + 1
    harbour = ndi.binary_opening(hl == biggest, iterations=2)
    return dict(X=X, Y=Y, S=S, coast=_outlines(mainland, 1, X, Y), hills=_outlines(mainland & (S > HILL), 0.5, X, Y), sea=_outlines((X > -93.6) & (Y > Y0 + 2) & (Y < Y1 - 0.5) & (X < np.interp(Y, my, mx) - 0.8), 1, X, Y),
                islands=_outlines(isl, 0.3, X, Y), sound=_outlines(sound, 1, X, Y), harbour=_outlines(harbour, 1, X, Y))


class Exact:
    """Write world km as design km through the run's own warp (all of it, as the run reads it, folds undone), so each
    piece lands where it is drawn. The outlines here are contours of a hilly surface, already as uneven as a real coast,
    so they need none of the warp's wobble; build.py's W() undoes only the widest warp and missed here by up to 2.5 km."""
    def __init__(self):
        from sim.tectonics import World, load_config
        c = load_config()
        self.w = World(128, None, c, (X0 - 4, X1 + 4, Y0 - 4, Y1 + 4))
        self.x0, self.z0 = self.w.x0 / 1000.0, self.w.z0 / 1000.0

    def __call__(self, pts):
        q = np.asarray(pts, float)
        r, c = (q[:, 1] - self.z0) / 0.128 - 0.5, (q[:, 0] - self.x0) / 0.128 - 0.5
        dx = ndi.map_coordinates(self.w.Xw - self.w.X, [r, c], order=1, mode="nearest")
        dy = ndi.map_coordinates(self.w.Yw - self.w.Y, [r, c], order=1, mode="nearest")
        d = np.round(np.stack([q[:, 0] + dx, q[:, 1] + dy], 1), 2)
        keep = [d[0]]
        for p in d[1:]:
            if np.hypot(*(p - keep[-1])) > 0.12:
                keep.append(p)
        while len(keep) > 3 and np.hypot(*(keep[0] - keep[-1])) <= 0.12:   # the spline refuses a closing point on the first
            keep.pop()
        return "[" + ", ".join("[%.2f, %.2f]" % tuple(p) for p in keep) + "]"


def pieces(MIXED, HARD, SOFT):
    """build.py's tuples: (name, land, outline, uplift, start_m, edge_km, rock, extra yaml lines, comment)."""
    sh = shapes()
    E = Exact()
    out = [("west_coast_sea", "west", sh["sea"][0][1], -0.03, -35, 2.0, "*lowland_beds", ["kept_share: 0.3"] + SOFT,
            "the drowned ground the hills stand in: it sinks slowly, so the valleys between them stay sea")]
    from studies.layout.shapes import wobble
    out.append(("west_nv_hills", "west", wobble("nvhills", [(-83.4, -33.6), (-78.4, -34.4), (-74.2, -33.2), (-72.2, -30.2), (-72.6, -26.6), (-75.6, -25.0), (-79.6, -25.6), (-82.6, -27.4)], 0.6, 4),
                0.3, 110, 2.0, "*greywacke", ["start_rough_m: 40", "rough: [0.5, 2.5]"],
                "a ring of low hills round New Vanton's harbour, so the range stands back from the water; it also covers the old drowned fault trough (west_inlet). The Boston Basin; the hills round Halifax"))
    for i, (a, pts, _) in enumerate(sh["coast"]):
        out.append((f"west_coast_land{'_' + str(i) if i else ''}", "west", pts, 0.17, 45, 0.35, MIXED, ["start_rough_m: 30", "rough: [0.5, 2.0]"],
                    "the coast's low ground: the zero contour of a hilly surface drowned by the sea's rise. Galicia's rias, Nova Scotia's south shore, Casco Bay" if i == 0 else None))
    for i, (a, pts, _) in enumerate(sh["hills"]):
        out.append((f"west_coast_hills_{i}", "west", pts, 0.3, 160, 0.8, MIXED, ["start_rough_m: 50", "rough: [0.6, 2.4]"],
                    "the hilly cores of the same ground, rising faster" if i == 0 else None))
    out.append(("west_nv_ridge", "west", _ridge(), 0.3, 140, 0.6, HARD, ["start_rough_m: 30", "rough: [0.7, 1.5]"],
                "a granite ridge across the drowned valley: the river cut a gorge through it, which the sea drowned as the narrows. Halifax's Narrows; New York's Narrows"))
    for i, (a, pts, _) in enumerate([t for t in sh["islands"] if t[0] >= 0.6][:14]):     # smaller ones never reach half weight
        big = a > 15
        out.append((f"west_coast_isle_{i}", "west", pts, 0.3, 220 if big else 150, 0.4 if big else 0.3, "*basement" if big else HARD,
                    ["start_rough_m: 50", "rough: [0.6, 2.4]"] if big else ["start_rough_m: 30", "rough: [0.7, 1.5]"],
                    ("the big island off the outer bay, with a sound behind it: shelter from the north-west swell. Long Island, Vancouver Island, Mount Desert" if big else
                     "islands in the outer bay and off the headlands: the tops of the same hills. Boston's harbour islands, Casco Bay, the Glenans") if i < 2 else None))
    for i, (a, pts, _) in enumerate(sh["sound"][:1]):
        out.append(("west_coast_sound", "west", pts, -0.08, -40, 0.35, "*lowland_beds", ["kept_share: 0.1"] + SOFT,
                    "the sound behind the big island, a drowned strike valley kept sinking so the island's and the shore's streams do not fill it. Long Island Sound; the Strait of Georgia in small"))
    for i, (a, pts, _) in enumerate(sh["harbour"][:1]):
        out.append(("west_nv_harbour", "west", pts, -0.1, -45, 0.35, "*greywacke", ["kept_share: 0.1"] + SOFT,
                    "New Vanton's harbour, the drowned valley itself: crooked channel, narrows, basin and side arms, kept sinking so it stays open. Halifax, Port Jackson, New York's Narrows and Upper Bay"))
    return [(n, l, E(p), *rest) for n, l, p, *rest in out]


def _ridge():
    from studies.layout.shapes import eel
    return eel("nvridge", RIDGE, [1.6, 1.9, 1.9, 1.5], 0.35)


if __name__ == "__main__":
    import sys
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sh = shapes()
    fig, ax = plt.subplots(figsize=(9, 13), dpi=90)
    ax.imshow(sh["S"], extent=(X0, X1, Y1, Y0), cmap="gist_earth", vmin=-3, vmax=3.5)
    ax.contour(sh["X"], sh["Y"], sh["S"], [0], colors="k", linewidths=0.8)
    ax.contour(sh["X"], sh["Y"], sh["S"], [HILL], colors="w", linewidths=0.5)
    for k, col in (("islands", "r"), ("harbour", "b")):
        for a, pts, _ in sh[k]:
            q = np.array(pts)
            ax.plot(q[:, 0], q[:, 1], col, lw=0.8)
    ax.set_xticks(range(int(X0), int(X1) + 1, 2)); ax.set_yticks(range(int(Y0), int(Y1) + 1, 2)); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(sys.argv[1] if len(sys.argv) > 1 else "/tmp/west_coast.png")
    print({k: [round(a, 1) for a, _, _ in sh[k]] for k in ("coast", "hills", "islands", "harbour")})
